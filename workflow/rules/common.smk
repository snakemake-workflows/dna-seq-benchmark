from urllib.parse import urlparse

import yaml
import json

if "all" in config.get("variant-calls", dict()):
    raise ValueError(
        "A callset given in the variant-calls section of the config may not be called 'all'. "
        "Please choose a different name."
    )

with open(workflow.source_path("../resources/presets.yaml")) as presets:
    presets = yaml.load(presets, Loader=yaml.SafeLoader)

benchmarks = presets["benchmarks"]
genomes = presets["genomes"]
callsets = config.get("variant-calls", dict())

# Raw callsets must be bgzipped VCF or BCF (see config/README.md). The workflow does
# not convert plain VCF input, so reject it here instead of failing deep in the DAG.
_invalid_raw_callsets = [
    (name, path)
    for name, callset in callsets.items()
    for path in (
        callset.get("path", "").values()
        if isinstance(callset.get("path", ""), dict)
        else [callset.get("path", "")]
    )
    if not path.endswith((".vcf.gz", ".bcf"))
]
if _invalid_raw_callsets:
    raise ValueError(
        "Raw variant calls given in variant-calls must be bgzipped VCF (.vcf.gz) or "
        "BCF (.bcf): "
        + ", ".join(f"{name}: {path}" for name, path in _invalid_raw_callsets)
        + ". Convert with e.g. 'bcftools view -Oz -o calls.vcf.gz calls.vcf' or "
        "'bcftools view -Ob -o calls.bcf calls.vcf', and index the result with "
        "'bcftools index --tbi calls.vcf.gz' or 'bcftools index calls.bcf'."
    )

benchmarks.update(config.get("custom-benchmarks", dict()))
used_benchmarks = {callset["benchmark"] for callset in callsets.values()}

used_callsets = {callset for callset in callsets.keys()}

somatic_callsets = {
    name
    for name, entries in callsets.items()
    if genomes[benchmarks[entries["benchmark"]]["genome"]].get("somatic")
}
germline_callsets = used_callsets - somatic_callsets

# Callsets that require VAF calculation (vaf-field: 'tbc').
tbc_callsets = {
    name for name, entries in callsets.items() if entries.get("vaf-field") == "tbc"
}

# Wildcard constraint patterns for callset-type-specific rules.
_UNMATCHABLE = "(?!x)x"
# Use as:  wildcard_constraints: callset=tbc_callset_constraint,
tbc_callset_constraint = "|".join(tbc_callsets) if tbc_callsets else _UNMATCHABLE
# Use as:  wildcard_constraints: callset=somatic_callset_constraint,
somatic_callset_constraint = (
    "|".join(somatic_callsets) if somatic_callsets else _UNMATCHABLE
)
germline_callset_constraint = (
    "|".join(germline_callsets) if germline_callsets else _UNMATCHABLE
)

used_genomes = {benchmarks[benchmark]["genome"] for benchmark in used_benchmarks}

used_benchmarks_callsets = [
    (benchmark, callset)
    for callset, entries in config["variant-calls"].items()
    for benchmark in used_benchmarks
    if entries["benchmark"] == benchmark
]


wildcard_constraints:
    benchmark="|".join(benchmarks),


if (
    any(callset["benchmark"] == "giab-NA12878-exome" for callset in callsets.values())
    and config["reference-genome"] != "grch38"
):
    raise ValueError(
        "grch38 must be set as reference-genome in the config if giab-NA12878-exome benchmark is used"
    )


repl_chr = "s/chr//"


low_coverages = {
    "lc_low": 1,
    "lc_medium": 10,
    "lc_high": 30,
}

high_coverages = {
    "hc_very_low": 1,
    "hc_low": 10,
    "hc_medium": 30,
    "hc_upper_medium": 50,
    "hc_high": 100,
    "hc_very_high": 300,
}

# ncbench is compatible with the NCBench platform; local adds follow-up rules on
# top of the ncbench results without changing them.
mode = config.get("mode", "ncbench")
if mode not in ("ncbench", "local"):
    raise ValueError(f"Invalid mode '{mode}'. Choose 'ncbench' or 'local'.")

# Fine coverage quantization (local only): 5x steps up to 350x, then one open
# interval. MAPQ matches the stratification run so both tracks use the same reads.
continuous_coverage_mapq = 59
continuous_coverage_steps = list(range(5, 351, 5))


common_src = [
    workflow.source_path("../scripts/common/__init__.py"),
    workflow.source_path("../scripts/common/classification.py"),
]


def get_reference_genome_build():
    if "reference-genome" not in config:
        raise ValueError("Missing required configuration: reference-genome")
    if config["reference-genome"] == "grch37":
        return "GRCh37"
    elif config["reference-genome"] == "grch38":
        return "GRCh38"
    else:
        raise ValueError(
            f"Invalid reference genome build: {config['reference-genome']}. Must be one of: grch37, grch38"
        )


def get_archive_input(wildcards):
    genome = genomes[wildcards.genome]
    if "archive" in genome:
        return f"resources/archives/{wildcards.genome}"
    else:
        return []


def get_archive_url(wildcards):
    genome = genomes[wildcards.genome]
    return genome["archive"]


def get_benchmark_bam_url(wildcards):
    return get_benchmark(wildcards.benchmark)["bam-url"]


def get_bwa_input(wildcards):
    benchmark = get_benchmark(wildcards.benchmark)
    if "bam-url" in benchmark:
        return expand(
            "resources/reads/{benchmark}.{read}.fq",
            read=[1, 2],
            benchmark=wildcards.benchmark,
        )
    else:
        return benchmark["fastqs"]


def get_mosdepth_quantize(wildcards):
    coverages = get_coverages(wildcards)
    return f'{":".join(map(str, sorted(coverages.values())))}:'


def get_truth_url(wildcards, input):
    genome = genomes[wildcards.genome]
    truth = genome["truth"][get_genome_build()]
    if isinstance(truth, dict):
        truth = truth[wildcards.truthset]
    if input.archive:
        return f"{input.archive}/{truth}"
    else:
        return truth


def get_truthsets(csi=False):
    def inner(wildcards):
        genome = genomes[wildcards.genome]
        truthsets = genome["truth"][get_genome_build()]
        if csi:
            return expand(
                "resources/variants/{genome}/{truthset}.truth.bcf.csi",
                genome=wildcards.genome,
                truthset=truthsets,
            )
        else:
            return expand(
                "resources/variants/{genome}/{truthset}.truth.bcf",
                genome=wildcards.genome,
                truthset=truthsets,
            )

    return inner


def get_confidence_bed_cmd(wildcards, input):
    genome = genomes[wildcards.genome]
    bed = genome["confidence-regions"][get_genome_build()]

    unpack_cmd = "| zcat " if bed.endswith(".gz") else ""

    if input.archive:
        return f"cat {input.archive}/{bed} {unpack_cmd}"
    if is_local_file(bed):
        return f"cat {bed} {unpack_cmd}"
    else:
        return f"curl --insecure -L {bed} {unpack_cmd}"


def get_genome_build():
    if "reference-genome" not in config:
        raise ValueError("Missing required configuration: reference-genome")
    return config["reference-genome"]


def get_cov_label(wildcards):
    coverages = get_coverages(wildcards)
    lower, upper = get_cov_interval(wildcards.cov, coverages)
    if upper:
        return f"{lower}:{upper}"
    return f"{lower}:inf"


def get_cov_interval(name, coverages):
    threshold = coverages[name]
    upper_bound = None

    greater = [cov for cov in coverages.values() if cov > threshold]
    if greater:
        upper_bound = min(greater)

    return threshold, upper_bound


def get_callset(wildcards):
    callset = config["variant-calls"][wildcards.callset]
    vcf = callset["path"]
    if callset.get("genome-build", "grch38") == "grch37":
        return "results/normalized-variants/{callset}.lifted.vcf.gz"
    elif callset.get("rename-contigs", False):
        return "results/normalized-variants/{callset}.replaced-contigs.vcf.gz"
    elif isinstance(vcf, dict):
        return "results/merge-callsets/{callset}.merged.vcf.gz"
    else:
        return get_raw_callset(wildcards)


def get_callset_merged(wildcards):
    callset = config["variant-calls"][wildcards.callset]
    vcf = callset["path"]
    if isinstance(vcf, dict):
        return "results/merge-callsets/{callset}.merged.vcf.gz"
    else:
        return get_raw_callset(wildcards)


def get_callset_correct_contigs(wildcards):
    callset = config["variant-calls"][wildcards.callset]
    vcf = callset["path"]
    if callset.get("rename-contigs", False):
        return ("results/normalized-variants/{callset}.replaced-contigs.vcf.gz",)
    elif isinstance(vcf, dict):
        return "results/merge-callsets/{callset}.merged.vcf.gz"
    else:
        return get_raw_callset(wildcards)


def get_raw_callset(wildcards):
    callset = config["variant-calls"][wildcards.callset]
    path = callset["path"]
    if isinstance(path, dict):
        return {"snvs": path["snvs"], "indels": path["indels"]}
    return path


def get_raw_callset_index(wildcards):
    callset = config["variant-calls"][wildcards.callset]
    path = callset["path"]
    if isinstance(path, dict):
        return {
            vartype: f"{p}{'.csi' if p.endswith('.bcf') else '.tbi'}"
            for vartype, p in path.items()
        }
    return path


def is_local_file(path):
    return urlparse(path).scheme == ""


def get_target_bed_input(wildcards):
    target_bed = get_benchmark(wildcards.benchmark)["target-regions"]
    if is_local_file(target_bed):
        return target_bed
    return []


def get_target_bed_statement(wildcards):
    target_bed = get_benchmark(wildcards.benchmark)["target-regions"]

    unpack_cmd = "| zcat " if target_bed.endswith(".gz") else ""

    if is_local_file(target_bed):
        return f"cat {target_bed} {unpack_cmd}"
    else:
        return f"curl --insecure -L {target_bed} {unpack_cmd}"


def get_target_regions(wildcards):
    if hasattr(wildcards, "benchmark"):
        benchmark_dict = get_benchmark(wildcards.benchmark)
        if "target-regions" in benchmark_dict:
            return f"resources/regions/{wildcards.benchmark}/target-regions.bed"
        else:
            return []
    else:
        benchmark_name = config["variant-calls"][wildcards.callset]["benchmark"]
        benchmark = get_benchmark(benchmark_name)
        if "target-regions" in benchmark:
            return f"resources/regions/{benchmark_name}/target-regions.bed"
        else:
            return []


def intersect_calls(wildcards):
    if get_target_regions(wildcards) == []:
        return False
    else:
        return True


def get_target_regions_intersect_statement(wildcards, input):
    if input.target:
        return f"bedtools intersect -a /dev/stdin -b {input.target} |"
    else:
        return ""


def get_liftover_statement(wildcards, input, output):
    benchmark = get_benchmark(wildcards.benchmark)
    if benchmark["grch37"] and not config["reference-genome"] == "grch37":
        return f"| liftOver /dev/stdin {input.liftover} {output} /dev/null"
    else:
        return f"> {output}"


def get_benchmark(benchmark):
    try:
        return benchmarks[benchmark]
    except KeyError:
        raise ValueError(
            f"Benchmark name {benchmark} does not occur in the custom-benchmarks section."
        )


def get_genome_truth(wildcards):
    genome_name = wildcards.genome
    genome = genomes[genome_name]

    truthset = genome["truth"][get_genome_build()]
    if isinstance(truthset, str):
        return f"resources/variants/{genome_name}/all.truth.bcf"
    else:
        return f"resources/variants/{genome_name}.merged.truth.bcf"


def get_benchmark_truth(wildcards):
    if hasattr(wildcards, "benchmark"):
        genome = get_benchmark(wildcards.benchmark)["genome"]
        if get_somatic_status(wildcards):
            return f"resources/variants/{genome}/all.truth.format-added.vcf.gz"
        else:
            return f"resources/variants/{genome}/all.truth.norm.bcf"
    else:
        return f"resources/variants/{wildcards.genome}/all.truth.norm.bcf"


def get_benchmark_renamed_truth(wildcards):
    genome = get_benchmark(wildcards.benchmark)["genome"]
    return f"resources/variants/{genome}/all.truth.replaced-contigs.vcf.gz"


def get_benchmark_renamed_truth_index(wildcards):
    genome = get_benchmark(wildcards.benchmark)["genome"]
    return f"resources/variants/{genome}/all.truth.replaced-contigs.vcf.gz.tbi"


def get_stratified_truth(suffix=""):
    def inner(wildcards):
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        return f"results/variants/{benchmark}.truth.cov-{{cov}}.vcf.gz{suffix}"

    return inner


def get_confidence_regions(wildcards):
    benchmark = get_benchmark(wildcards.benchmark)
    return f"resources/regions/{benchmark['genome']}.confidence-regions.bed"


def get_test_regions(wildcards):
    benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
    return f"resources/regions/{benchmark}/test-regions.cov-{{cov}}.bed"


def get_rename_contig_file(wildcards):
    if hasattr(wildcards, "callset"):
        if config["variant-calls"][wildcards.callset].get(
            "genome-build", "grch38"
        ) == "grch37" and config["variant-calls"][wildcards.callset].get(
            "rename-contigs", False
        ):
            return workflow.source_path(
                "../resources/rename-contigs/grch37_ucsc2ensembl.txt"
            )
        if config["variant-calls"][wildcards.callset].get(
            "genome-build", "grch38"
        ) == "grch38" and config["variant-calls"][wildcards.callset].get(
            "rename-contigs", False
        ):
            return workflow.source_path(
                "../resources/rename-contigs/grch38_ucsc2ensembl.txt"
            )
    if hasattr(wildcards, "genome"):
        if config["reference-genome"] == "grch37":
            return workflow.source_path(
                "../resources/rename-contigs/grch37_ucsc2ensembl.txt"
            )
        elif config["reference-genome"] == "grch38":
            return workflow.source_path(
                "../resources/rename-contigs/grch38_ucsc2ensembl.txt"
            )
    else:
        return config["variant-calls"][wildcards.callset].get("rename-contigs", False)


def get_norm_params(wildcards):
    target = ""
    if config.get("limit-reads"):
        target = "--targets 1"
    return f"--atomize --atom-overlaps . --check-ref s --rm-dup exact -m-both {target}"


def get_mosdepth_input(bai=False):
    ext = ".bai" if bai else ""

    def inner(wildcards):
        benchmark = get_benchmark(wildcards.benchmark)
        bam = benchmark.get("bam")
        if bam:
            if "bai" in benchmark and bai:
                return benchmark["bai"]
            return f"{bam}{ext}"
        else:
            return f"results/read-alignments/{wildcards.benchmark}.dedup.bam{ext}"

    return inner


def _get_nonempty_coverages(callset):
    benchmark = config["variant-calls"][callset]["benchmark"]
    benchmark_dict = get_benchmark(benchmark)
    if benchmark_dict.get("high-coverage", False):
        coverages = high_coverages
    else:
        coverages = low_coverages

    def isempty(cov):
        with (
            checkpoints.stat_truth.get(benchmark=benchmark, cov=cov)
            .output[0]
            .open() as f
        ):
            stat = json.load(f)
        return stat["isempty"]

    return [cov for cov in coverages if not isempty(cov)]


def get_nonempty_coverages(wildcards):
    return _get_nonempty_coverages(wildcards.callset)


def get_coverages(wildcards):
    if hasattr(wildcards, "benchmark"):
        high_cov_status = benchmarks[wildcards.benchmark].get("high-coverage")
    else:
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        high_cov_status = benchmarks[benchmark].get("high-coverage")
    if high_cov_status:
        coverages = high_coverages
    else:
        coverages = low_coverages
    return coverages


def get_coverages_of_callset(callset):
    benchmark = config["variant-calls"][callset]["benchmark"]
    high_cov_status = benchmarks[benchmark].get("high-coverage")
    if high_cov_status:
        coverages = high_coverages
    else:
        coverages = low_coverages
    return coverages


def get_somatic_status(wildcards):
    if hasattr(wildcards, "benchmark"):
        return genomes[benchmarks[wildcards.benchmark]["genome"]].get("somatic")
    elif hasattr(wildcards, "callset"):
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        return genomes[benchmarks[benchmark]["genome"]].get("somatic")
    else:
        return genomes[wildcards.genome].get("somatic")


def get_somatic_sample_name(wildcards):
    return config["variant-calls"][wildcards.callset].get("tumor_sample_name")


def get_somatic_flag(wildcards):
    if get_somatic_status(wildcards):
        somatic_flag = f"--squash-ploidy --sample truth,ALT"
    else:
        somatic_flag = ""
    return somatic_flag


def _normalise_vaf_field(value):
    """Return VAF field spec: dict for pre-existing fields, FORMAT/VAF for tbc."""
    if value is None:
        return None
    if value == "tbc":
        return {"field": "FORMAT", "name": "VAF"}
    return value


def get_vaf_fields(wildcards):
    vaf_callset = config["variant-calls"][wildcards.callset].get("vaf-field")

    benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
    vaf_benchmark = benchmarks[benchmark].get("vaf-field")

    # tbc means the VAF will be *calculated* via the calculate_vaf rule,
    # so downstream scripts should read from the VAF FORMAT field instead
    # of a specific pre-existing field.
    return (
        _normalise_vaf_field(vaf_callset),
        _normalise_vaf_field(vaf_benchmark),
    )


def get_vaf_status(wildcards):
    """Return True if VAF is available (pre-existing or calculated).

    Priority: callset-level vaf-field > benchmark-level vaf-field.
    """
    callset_name = getattr(wildcards, "callset", None)

    # Check callset-level first (more specific)
    if callset_name:
        vaf_callset = config["variant-calls"].get(callset_name, {}).get("vaf-field")
        if vaf_callset is not None:
            return True

    # Get benchmark
    if hasattr(wildcards, "benchmark"):
        benchmark = wildcards.benchmark
    elif callset_name:
        benchmark = config["variant-calls"][callset_name].get("benchmark")
    else:
        return False

    # Check benchmark-level
    vaf_benchmark = benchmarks.get(benchmark, {}).get("vaf-field")
    if vaf_benchmark is not None:
        return True
    return False


def get_vaf_calc_status(wildcards):
    """Return True if VAF must be calculated (callset has vaf-field: 'tbc')."""
    callset_name = getattr(wildcards, "callset", None)
    if callset_name:
        return config["variant-calls"].get(callset_name, {}).get("vaf-field") == "tbc"
    return False


def get_normalized_calls_input(wildcards):
    """Return the input path for the normalize_calls rule."""
    if intersect_calls(wildcards):
        return "results/normalized-variants/{callset}_intersected.vcf"
    return "results/filtered-variants/{callset}_restricted.bcf"


def get_vaf_calculated_input(wildcards, callset):
    """Return the input path for tbc callsets (VAF-calculated BCF) or regular BCF."""
    if wildcards.get("callset") in tbc_callsets:
        return f"results/calculate-vaf/{callset}.added-vaf.bcf"
    return f"results/filtered-variants/{callset}.bcf"


def calc_vaf_args(wildcards):
    """Return CLI arguments for the calculate_vaf rule.

    When vaf-field is 'tbc' and vaf-numerator/vaf-denominator are set,
    calculate VAF from those two fields. Otherwise, calculate from AD.
    """
    callset_name = getattr(wildcards, "callset", None)
    if not callset_name:
        return ""
    callset = config["variant-calls"].get(callset_name, {})
    if callset.get("vaf-field") != "tbc":
        return ""

    num = callset.get("vaf-numerator")
    den = callset.get("vaf-denominator")

    if num and den:
        return (
            f"--num-field {num.get('field')} --num-name {num.get('name')} "
            f"--den-field {den.get('field')} --den-name {den.get('name')}"
        )
    return "--from-ad"


def get_precision_recall_input(wildcards):
    if get_somatic_status(wildcards):
        return {
            "fp": f"results/fp-fn/callsets/{wildcards.callset}/{wildcards.cov}.fp.tsv",
            "fn": f"results/fp-fn/callsets/{wildcards.callset}/{wildcards.cov}.fn.tsv",
            "tp": f"results/fp-fn/callsets/{wildcards.callset}/{wildcards.cov}.tp.tsv",
            "tp_baseline": f"results/fp-fn/callsets/{wildcards.callset}/{wildcards.cov}.tp-baseline.tsv",
        }
    else:
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        return {
            "calls": f"results/vcfeval/{wildcards.callset}/{wildcards.cov}/output.vcf.gz",
            "idx": f"results/vcfeval/{wildcards.callset}/{wildcards.cov}/output.vcf.gz.tbi",
            "common_src": common_src,
            "truth": f"results/variants/{benchmark}.truth.cov-{wildcards.cov}.vcf.gz",
            "truth_idx": f"results/variants/{benchmark}.truth.cov-{wildcards.cov}.vcf.gz.tbi",
            "query": f"results/stratified-variants/{wildcards.callset}/{wildcards.cov}.vcf.gz",
            "query_idx": f"results/stratified-variants/{wildcards.callset}/{wildcards.cov}.vcf.gz.tbi",
        }


def get_fp_fn_expression(wildcards):
    vaf_callset, vaf_benchmark = get_vaf_fields(wildcards)
    if hasattr(wildcards, "classification") and (
        wildcards.classification == "fn" or wildcards.classification == "tp-baseline"
    ):
        vaf = vaf_benchmark
    else:
        vaf = vaf_callset

    if vaf is not None:
        vaf_expr = f'{vaf["field"]}["{vaf["name"]}"]'
        return f"CHROM, POS, ALT, REF, {vaf_expr}"
    return "CHROM, POS, ALT, REF"


def get_rename_expression(wildcards):
    fp_fn_expr = get_fp_fn_expression(wildcards)
    expr_list = fp_fn_expr.split(", ")
    if len(expr_list) == 5:
        rename_list = ["chromosome", "position", "alt_allele", "ref_allele", "vaf"]
    else:
        rename_list = ["chromosome", "position", "alt_allele", "ref_allele"]
    return {expr: rename for expr, rename in zip(expr_list, rename_list)}


def get_high_coverage_status(wildcards):
    if hasattr(wildcards, "benchmark"):
        benchmark = get_benchmark(wildcards.benchmark)
        return benchmark.get("high-coverage", False)
    else:
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        return benchmarks[benchmark].get("high-coverage", False)


def get_collect_stratifications_input(wildcards):
    import json

    return expand(
        "results/precision-recall/callsets/{{callset}}/{cov}.{{vartype}}.{{mode}}.tsv",
        cov=get_nonempty_coverages(wildcards),
    )


def _get_fp_fn_classifications(wildcards):
    """Return the list of classifications to collect for the given callset/genome."""
    return ["fp", "fn", "tp", "tp-baseline"]


def get_collect_stratifications_fp_fn_input(wildcards):
    return expand(
        "results/fp-fn/callsets/{{callset}}/{cov}.{{classification}}.tsv",
        cov=get_nonempty_coverages(wildcards),
        classification=_get_fp_fn_classifications(wildcards),
    )


# --- Continuous coverage annotation (local mode only) ---


def get_continuous_coverage_quantize(wildcards=None):
    """mosdepth --quantize string: 0:1 keeps single-read positions apart, the
    trailing colon puts everything above the last step into one open interval."""
    return ":".join(str(s) for s in sorted({0, 1, *continuous_coverage_steps})) + ":"


def get_continuous_coverage_arguments(wildcards=None):
    return f"--mapq {continuous_coverage_mapq}"


def get_continuous_coverage(wildcards):
    benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
    return f"results/coverage-continuous/{benchmark}/coverage.quantized.bed.gz"


def get_continuous_coverage_index(wildcards):
    return f"{get_continuous_coverage(wildcards)}.tbi"


def get_continuous_coverage_rename_map(wildcards):
    # Aligns a UCSC style coverage track with the Ensembl style variant tables.
    build = config["variant-calls"][wildcards.callset].get("genome-build", "grch38")
    return workflow.source_path(f"../resources/rename-contigs/{build}_ucsc2ensembl.txt")


def get_collect_coverage_annotated_input(wildcards):
    return expand(
        "results/fp-fn-cov-ann/callsets/{{callset}}/{cov}.{{classification}}.tsv",
        cov=get_nonempty_coverages(wildcards),
        classification=_get_fp_fn_classifications(wildcards),
    )


def get_coverage_annotation_targets(wildcards=None):
    if mode != "local":
        return []
    classifications = ["fp", "fn", "tp", "tp-baseline"]
    return expand(
        "results/fp-fn-cov-ann/callsets/{callset}.{classification}.tsv",
        callset=used_callsets,
        classification=classifications,
    ) + expand(
        # the report uses the annotated table, keep the ncbench one in the DAG
        "results/fp-fn/callsets/{callset}.{classification}.tsv",
        callset=used_callsets,
        classification=classifications,
    )


def get_fp_fn_callset_report_table(wildcards):
    """Annotated table in local mode (same rows, two extra columns)."""
    prefix = "fp-fn-cov-ann" if mode == "local" else "fp-fn"
    return f"results/{prefix}/callsets/{{callset}}.{{classification}}.tsv"


def get_fp_fn_reports(wildcards):
    for genome in used_genomes:
        yield from expand(
            "results/report/fp-fn/genomes/{genome}/{cov}/{classification}",
            genome=genome,
            cov={
                cov
                for callset in get_genome_callsets(genome)
                for cov in _get_nonempty_coverages(callset)
            },
            classification=["fp", "fn"],
        )


def get_fp_fn_reports_benchmarks(wildcards):
    for genome in used_genomes:
        yield from expand(
            "results/report/fp-fn/benchmarks/{benchmark}/{classification}",
            benchmark={benchmark for benchmark in used_benchmarks},
            classification=["fp", "fn"],
        )


def get_benchmark_callsets(benchmark):
    return [
        callset
        for callset, entries in config["variant-calls"].items()
        if entries["benchmark"] == benchmark
    ]


def get_collect_precision_recall_input(wildcards):
    callsets = get_benchmark_callsets(wildcards.benchmark)
    return expand(
        "results/precision-recall/callsets/{callset}.{{vartype}}.{{mode}}.tsv",
        callset=callsets,
    )


def get_report_precision_recall_input(wildcards):
    table = "results/precision-recall/benchmarks/{benchmark}.{vartype}.base.tsv"
    if get_vaf_status(wildcards):
        stratified_table = "results/precision-recall/benchmarks/{benchmark}.{vartype}.vaf-stratified.tsv"
        return [table, stratified_table]
    else:
        return [table]


def get_collect_fp_fn_benchmark_input(wildcards):
    callsets = get_benchmark_callsets(wildcards.benchmark)
    return expand(
        "results/fp-fn/callsets/{callset}.{{classification}}.tsv",
        callset=callsets,
        classification=_get_fp_fn_classifications(wildcards),
    )


def get_genome_name(wildcards):
    if hasattr(wildcards, "benchmark"):
        return get_benchmark(wildcards.benchmark).get("genome")
    if hasattr(wildcards, "callset"):
        benchmark = config["variant-calls"][wildcards.callset]["benchmark"]
        return get_benchmark(benchmark).get("genome")
    else:
        return wildcards.genome


def get_genome_version(wildcards):
    return genomes[get_genome_name(wildcards)].get("version")


def get_genome_callsets(genome):
    return sorted(
        callset
        for callset, entries in config["variant-calls"].items()
        if benchmarks[entries["benchmark"]]["genome"] == genome
    )


def get_callsets_labels(callsets):
    return sorted(
        set(
            label
            for callset in callsets
            for label in config["variant-calls"][callset].get("labels", [])
        )
    )


def get_callset_label_entries(callsets):
    labels = get_callsets_labels(callsets)

    def get_label_row(label):
        def labelval(label, callset):
            return config["variant-calls"][callset].get("labels", dict()).get(label)

        return {
            callset: labelval(label, callset)
            for callset in callsets
            if labelval(label, callset)
        }

    return [get_label_row(label) for label in labels]


def get_collect_fp_fn_callsets(wildcards):
    callsets = get_genome_callsets(wildcards.genome)
    callsets = [
        callset
        for callset in callsets
        if wildcards.cov in get_coverages_of_callset(callset)
    ]
    return callsets


def get_collect_fp_fn_input(wildcards):
    callsets = get_collect_fp_fn_callsets(wildcards)
    return expand(
        "results/fp-fn/callsets/{callset}/{{cov}}.{{classification}}.tsv",
        callset=callsets,
        classification=_get_fp_fn_classifications(wildcards),
    )


def get_collect_fp_fn_labels(wildcards):
    callsets = get_collect_fp_fn_callsets(wildcards)
    return get_callset_label_entries(callsets)


def get_collect_precision_recall_labels(wildcards):
    callsets = get_benchmark_callsets(wildcards.benchmark)
    return get_callset_label_entries(callsets)


if "variant-calls" in config:

    wildcard_constraints:
        callset="|".join(config["variant-calls"]),
        classification="fp|fn|tp|tp-baseline",
        comparison="genotype|existence",
        vartype="snvs|indels",


def get_tabix_revel_params():
    # Indexing of REVEL-score file where the column depends on the reference
    build = get_reference_genome_build()
    column = 2 if build == "GRCh37" else 3
    return f"-f -s 1 -b {column} -e {column}"


def get_plugin_aux(plugin, index=False):
    build = get_reference_genome_build()
    if plugin == "REVEL":
        suffix = ".tbi" if index else ""
        if config.get("limit-reads"):
            if build == "GRCh37":
                raise ValueError(
                    "The downsampled REVEL table is only available for GRCh38"
                )
            return workflow.source_path(
                "../resources/ci-test-references/new_tabbed_revel_grch38.1pct.tsv.gz{suffix}".format(
                    suffix=suffix
                )
            )
        return "resources/revel_scores.tsv.gz{suffix}".format(suffix=suffix)
    return []


def get_vep_cache_dir():
    if config.get("limit-reads"):
        return access.random("resources/vep/cache_downsampled")
    return access.random("resources/vep/cache")
