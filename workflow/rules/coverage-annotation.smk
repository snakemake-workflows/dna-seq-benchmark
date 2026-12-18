# Continuous coverage annotation (local mode only)
#
# The main workflow stratifies regions into a few coverage bins, which is right for
# stratifying precision/recall but discards the actual depth at a variant. Here
# mosdepth runs a second time with a fine quantization and two columns are appended
# to every final FP / FN / TP row:
#
#   coverage_continuous  depth at the variant's start position
#   callability          coverage_continuous * VAF, the expected alt-allele reads
#
# The callability score is the single axis on which a somatic variant becomes
# detectable. These rules write next to the ncbench results, leaving them untouched.
# Included for `mode: local` in the Snakefile.


use rule mosdepth as mosdepth_continuous with:
    input:
        bam=get_mosdepth_input(),
        bai=get_mosdepth_input(bai=True),
    output:
        quant="results/coverage-continuous/{benchmark}/coverage.quantized.bed.gz",
        summary="results/coverage-continuous/{benchmark}/coverage.mosdepth.summary.txt",
    log:
        "logs/mosdepth-continuous/{benchmark}.log",
    threads: 8  # this value - 1 is passed to --threads
    params:
        extra=get_continuous_coverage_arguments,
        quantize=get_continuous_coverage_quantize,


# The annotation looks coverage up per variant through a tabix index; a full sweep
# over a WGS coverage track would mean hundreds of millions of rows per table.
# Indexing through pysam keeps this to the env that already provides it.
rule index_continuous_coverage:
    input:
        "results/coverage-continuous/{benchmark}/coverage.quantized.bed.gz",
    output:
        "results/coverage-continuous/{benchmark}/coverage.quantized.bed.gz.tbi",
    log:
        "logs/index-continuous-coverage/{benchmark}.log",
    conda:
        "../envs/pysam.yaml"
    shell:
        "python -c \"import pysam; pysam.tabix_index('{input}', preset='bed', force=True)\" 2> {log}"


rule annotate_coverage:
    input:
        table="results/fp-fn/callsets/{callset}/{cov}.{classification}.tsv",
        coverage=lambda wildcards: get_continuous_coverage(wildcards),
        coverage_index=lambda wildcards: get_continuous_coverage_index(wildcards),
        rename=get_continuous_coverage_rename_map,
    output:
        "results/fp-fn-cov-ann/callsets/{callset}/{cov}.{classification}.tsv",
    log:
        "logs/annotate-coverage/{callset}/{cov}.{classification}.log",
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/annotate-coverage.py"


rule collect_coverage_annotated:
    input:
        get_collect_coverage_annotated_input,
    output:
        "results/fp-fn-cov-ann/callsets/{callset}.{classification}.tsv",
    log:
        "logs/collect-coverage-annotated/{callset}.{classification}.log",
    # Same reason as collect_stratifications_fp_fn: run after precision/recall so
    # that callsets which match nothing do not blow up memory.
    priority: 1
    conda:
        "../envs/stats.yaml"
    params:
        coverages=get_nonempty_coverages,
        coverage_lower_bounds=get_coverages,
    script:
        "../scripts/collect-stratifications-fp-fn.py"
