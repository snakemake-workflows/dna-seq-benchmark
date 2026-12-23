rule norm_vcf:
    input:
        "{prefix}.vcf.gz",
    output:
        temp("{prefix}.norm.vcf"),
    log:
        "logs/norm/{prefix}.norm.log",
    params:
        extra="--rm-dup none -m-any",
    wrapper:
        "v9.19.5/bio/bcftools/norm"


rule index_vcf:
    input:
        "{prefix}.vcf.gz",
    output:
        "{prefix}.vcf.gz.tbi",
    log:
        "logs/bcftools-index-vcf/{prefix}.log",
    conda:
        "../envs/tools.yaml"
    wrapper:
        "v9.19.5/bio/bcftools/index"


rule index_bcf:
    input:
        "{prefix}.bcf",
    output:
        "{prefix}.bcf.csi",
    log:
        "logs/bcftools-index-bcf/{prefix}.log",
    conda:
        "../envs/tools.yaml"
    wrapper:
        "v9.19.5/bio/bcftools/index"


rule sort_vcf:
    input:
        "{prefix}.vcf.gz",
    output:
        "{prefix}.sorted.vcf.gz",
    log:
        "logs/bcftools-sort-vcf/{prefix}.log",
    wrapper:
        "v9.19.5/bio/bcftools/sort"
