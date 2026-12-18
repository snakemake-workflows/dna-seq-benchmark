from collections import defaultdict
import sys
import numpy as np

sys.stderr = open(snakemake.log[0], "w")

import csv
import pysam

from common.classification import CompareExistence, Class, is_het


def get_vaf_from_record(record, field, name):
    """Extract VAF value from a record, handling FORMAT and INFO fields."""
    try:
        if field == "INFO":
            vaf = record.info.get(name)
        else:
            sample_name = list(record.samples.keys())[0]
            vaf = record.samples[sample_name].get(name)
    except (KeyError, IndexError, AttributeError):
        return float('nan')

    if isinstance(vaf, (list, tuple, np.ndarray, np.generic)):
        if hasattr(vaf, 'item'):
            vaf = vaf.item()
        elif len(vaf) > 0:
            vaf = vaf[0]
        else:
            return float('nan')

    if isinstance(vaf, str):
        vaf = float(vaf.replace("%", "")) / 100

    if hasattr(vaf, 'item'):
        vaf = vaf.item()

    try:
        return float(vaf)
    except (ValueError, TypeError):
        return float('nan')


cmp = CompareExistence()
varfile = pysam.VariantFile(snakemake.input.calls)
truth = pysam.VariantFile(snakemake.input.truth)
query = pysam.VariantFile(snakemake.input.query)
vaf_fields = snakemake.params.vaf_fields
if vaf_fields and len(vaf_fields) > 0 and vaf_fields[0] is not None:
    vaf_field_query = vaf_fields[0]["field"]
    vaf_field_name_query = vaf_fields[0]["name"]
else:
    vaf_field_query = None
    vaf_field_name_query = None
if vaf_fields and len(vaf_fields) > 1 and vaf_fields[1] is not None:
    vaf_field_truth = vaf_fields[1]["field"]
    vaf_field_name_truth = vaf_fields[1]["name"]
else:
    vaf_field_truth = None
    vaf_field_name_truth = None


def _match_allele_index(rec, alts):
    """Index of any allele in `alts` within `rec.alts`, or None.

    `alts` is the frozenset on the Classification; every yielded classification
    already carries exactly one allele.
    """
    if rec.alts is None:
        return None
    for i, a in enumerate(rec.alts):
        if a in alts:
            return i
    return None


def _fetch_for_allele(varfile, record, alts, vaf_field, vaf_field_name):
    """VAF of the query/truth record that actually carries `alts`.

    A locus can be covered by several records with different ALT alleles, each
    with its own VAF. Taking simply the first overlapping record would attach
    another allele's VAF to this row, and once coverage is multiplied in that
    becomes a wrong callability score. So match REF and ALT, and take the
    per-allele element when the field is Number=A.
    """
    if vaf_field is None:
        return float("nan")
    try:
        for rec in varfile.fetch(record.contig, record.start, record.stop):
            if rec.ref != record.ref:
                continue
            idx = _match_allele_index(rec, alts)
            if idx is None:
                continue
            value = (
                rec.info[vaf_field_name]
                if vaf_field == "INFO"
                else rec.samples[0][vaf_field_name]
            )
            value = _per_allele_value(value, idx)
            if value is not None:
                return value
    except (KeyError, IndexError, ValueError):
        pass
    return float("nan")


def _per_allele_value(value, idx):
    """Pick element idx if value is a per-allele sequence, else value itself."""
    if isinstance(value, (list, tuple)) or (
        hasattr(value, "__len__") and not isinstance(value, str)
    ):
        try:
            return value[idx] if idx < len(value) else None
        except TypeError:
            return value
    return value


def _gt_str(gt):
    """Format GT tuple/list into a string, safe for partial no-calls."""
    if any(g is None for g in gt):
        return "/".join("." if g is None else str(g) for g in gt)
    return "/".join(str(g) for g in sorted(gt))


with open(snakemake.output[0], "w", newline="") as outfile:
    writer = csv.writer(outfile, delimiter="\t")
    writer.writerow(
        [
            "vaf",
            "class",
            "chromosome",
            "position",
            "ref_allele",
            "alt_allele",
            "true_genotype",
            "predicted_genotype",
        ]
    )
    for record in varfile:
        for c in cmp.classify(record):
            if c.cls == Class.FP and snakemake.wildcards.classification == "fp":
                classification = "FP"
                truth_gt = "0/0"
                query_gt = "0/1" if is_het(record, 1, c.variant) else "1/1"
                vaf = _fetch_for_allele(
                    query, record, c.variant.alts, vaf_field_query, vaf_field_name_query
                )

            elif c.cls == Class.TP_query and snakemake.wildcards.classification == "tp":
                classification = "TP"
                truth_gt = _gt_str(record.samples[0].get("GT", [None, None]))
                query_gt = _gt_str(record.samples[1].get("GT", [None, None]))
                # For TP, try VAF from query first, fall back to truth
                vaf = _fetch_for_allele(
                    query, record, c.variant.alts, vaf_field_query, vaf_field_name_query
                )
                if vaf != vaf:
                    vaf = _fetch_for_allele(
                        truth,
                        record,
                        c.variant.alts,
                        vaf_field_truth,
                        vaf_field_name_truth,
                    )

            elif (
                c.cls == Class.TP_truth
                and snakemake.wildcards.classification == "tp-baseline"
            ):
                classification = "TP-BASELINE"
                truth_gt = _gt_str(record.samples[0].get("GT", [None, None]))
                query_gt = _gt_str(record.samples[1].get("GT", [None, None]))
                # For TP-baseline, use truth VAF
                vaf = _fetch_for_allele(
                    truth,
                    record,
                    c.variant.alts,
                    vaf_field_truth,
                    vaf_field_name_truth,
                )

            elif c.cls == Class.FN and snakemake.wildcards.classification == "fn":
                classification = "FN"
                truth_gt = "0/1" if is_het(record, 0, c.variant) else "1/1"
                query_gt = ""
                vaf = _fetch_for_allele(
                    truth, record, c.variant.alts, vaf_field_truth, vaf_field_name_truth
                )
            else:
                continue

            # For TP and TP-BASELINE, VAF can come from either sample
            if isinstance(vaf, tuple):
                vaf = vaf[0]
            if isinstance(vaf, str):
                vaf = float(vaf.replace("%", "")) / 100

            for alt in c.variant.alts:
                writer.writerow(
                    [
                        vaf,
                        classification,
                        record.contig,
                        record.pos,
                        record.ref,
                        alt,
                        truth_gt,
                        query_gt,
                    ]
                )
