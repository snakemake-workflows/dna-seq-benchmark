"""Annotate FP / FN / TP tables with continuous coverage and a callability score.

Two columns are appended to the input table:

coverage_continuous
    Depth reported by the continuous (finely quantized) mosdepth run at the
    variant's start position. The value is the lower bound of the mosdepth
    coverage interval, e.g. the ``25`` of the quantized label ``25:30``.

callability
    ``coverage_continuous * vaf``, i.e. the number of alternative-allele reads
    expected at the locus. It collapses the coverage and VAF axes into the single
    number on which a somatic variant becomes detectable.

The coverage BED is accessed through its tabix index, so cost scales with the
number of variants and not with the (potentially hundreds of millions of rows)
coverage track.

Contig names are aligned with the `rename-contigs` table that the workflow uses
to normalise variant calls. The continuous coverage is measured on the benchmark
BAM, which may use UCSC style contig names (``chr1``) while the variant table uses
Ensembl style (``1``), so both sides are reduced to the same name before being
joined. Only contigs that the table maps are renamed; everything else is compared
as is.

Rows without a coverage interval or without a VAF get NaN in the affected column.
"""

import sys

sys.stderr = open(snakemake.log[0], "w")

import re

import numpy as np
import pandas as pd
import pysam

CHROM_CANDIDATES = ("chromosome", "CHROM", "chrom", "contig", "CHR")
POS_CANDIDATES = ("position", "POS", "pos")
NUMBER = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def read_rename_map(path):
    """Read a `rename-contigs` file (old name, new name per line) as a dict."""
    rename = {}
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            # The motif keeps this working for the TAB separated files in
            # resources/rename-contigs while tolerating commented lines.
            if len(fields) < 2 or line.startswith("#"):
                continue
            rename[fields[0]] = fields[1]
    return rename


class ContigNames:
    """Align contig names of the coverage track and the variant table.

    The rename table targets UCSC style names, so renaming is only applied to a
    contig that the table actually mentions. Applying it the other way round (and
    stripping ``chr`` from Ensembl names) is a no-op on the workflow's own files,
    which keeps this correct for both conventions.
    """

    def __init__(self, rename):
        self.rename = rename

    def canonical(self, contig):
        contig = str(contig)
        renamed = self.rename.get(contig)
        if renamed is not None:
            return renamed
        if contig.startswith("chr"):
            return self.rename.get(contig, contig[3:])
        return contig


def parse_vaf(value):
    """Coerce a VAF cell to float, tolerating percentages and dict renderings."""
    if not isinstance(value, str):
        return float(value)

    value = value.strip().strip('"')
    if not value or value in (".", "nan", "None", "NA"):
        return np.nan
    if value.startswith("{"):
        # vembrane renders per-sample FORMAT dicts, e.g. "{'TUMOR': 0.31}".
        value = value.strip("{}").split(":")[-1]
    if value.endswith("%"):
        return float(value.rstrip("%")) / 100.0

    match = NUMBER.search(value)
    return float(match.group()) if match else np.nan


def interval_lower_bound(record):
    """Return the coverage value encoded in a mosdepth BED record."""
    fields = record.split("\t")
    if len(fields) < 4:
        return np.nan
    label = fields[3].split(":")[0]
    try:
        return float(label)
    except ValueError:
        return np.nan


class CoverageLookup:
    """Position -> quantized depth, resolved through a tabix-indexed BED."""

    def __init__(self, path, names):
        self.tabix = pysam.TabixFile(path)
        self.names = names
        self.contigs = set(self.tabix.contigs)
        self.by_canonical = {names.canonical(c): c for c in self.tabix.contigs}
        self.cache = {}
        self.unresolved = set()

    def resolve_contig(self, contig):
        contig = str(contig)
        if contig in self.contigs:
            return contig
        resolved = self.by_canonical.get(self.names.canonical(contig))
        if resolved is None:
            self.unresolved.add(contig)
        return resolved

    def depth(self, contig, pos):
        key = (contig, pos)
        if key in self.cache:
            return self.cache[key]

        value = np.nan
        resolved = self.resolve_contig(contig)
        if resolved is not None and pos > 0:
            # 0-based half-open query of the single base pos (1-based).
            try:
                for record in self.tabix.fetch(resolved, pos - 1, pos):
                    value = interval_lower_bound(record)
                    break
            except ValueError:
                # Position outside the contig or contig absent from the index.
                value = np.nan

        self.cache[key] = value
        return value


table = pd.read_csv(snakemake.input.table, sep="\t")

if table.empty:
    table["coverage_continuous"] = pd.Series(dtype=float)
    table["callability"] = pd.Series(dtype=float)
    table.to_csv(snakemake.output[0], sep="\t", index=False)
    print(f"empty input table, wrote {snakemake.output[0]}", file=sys.stderr)
    sys.exit(0)

chrom_col = next((c for c in CHROM_CANDIDATES if c in table.columns), None)
pos_col = next((c for c in POS_CANDIDATES if c in table.columns), None)
if chrom_col is None or pos_col is None:
    raise ValueError(
        f"no chromosome/position column found in {snakemake.input.table} "
        f"(columns: {list(table.columns)})"
    )

positions = pd.to_numeric(table[pos_col], errors="coerce")
if positions.isna().any():
    print(
        f"{int(positions.isna().sum())} rows carry no numeric position, "
        "their coverage stays NaN",
        file=sys.stderr,
    )

names = ContigNames(read_rename_map(snakemake.input.rename))
lookup = CoverageLookup(snakemake.input.coverage, names)
table["coverage_continuous"] = [
    np.nan if pd.isna(pos) else lookup.depth(contig, int(pos))
    for contig, pos in zip(table[chrom_col], positions)
]

if "vaf" in table.columns:
    vaf = table["vaf"].map(parse_vaf)
else:
    vaf = pd.Series(np.nan, index=table.index)
    print("no vaf column, callability will be NaN", file=sys.stderr)

table["callability"] = table["coverage_continuous"] * vaf

table.to_csv(snakemake.output[0], sep="\t", index=False)

print(
    f"annotated {len(table)} rows; "
    f"{int(table['coverage_continuous'].notna().sum())} with coverage, "
    f"{int(table['callability'].notna().sum())} with a callability score, "
    f"{len(lookup.cache)} distinct loci queried",
    file=sys.stderr,
)
if lookup.unresolved:
    # Loud instead of a silently all-NaN table: this is the symptom of a bam whose
    # contigs match neither the reference genome nor the rename table.
    print(
        f"WARNING: {len(lookup.unresolved)} contig(s) of the variant table are "
        f"absent from the coverage track, their rows stay NaN: "
        f"{sorted(lookup.unresolved)[:10]}",
        file=sys.stderr,
    )
