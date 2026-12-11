process PLINK_FILL_MISSING_A2 {
    tag "$meta.id:$meta.scenario"
    label 'process_low'

    conda 'bioconda::plink=1.90b7.7'
    container 'quay.io/biocontainers/plink:1.90b7.7--h18e278d_1'

    input:
    tuple val(meta), path(masked)

    output:
    tuple val(meta), path('*.naive.vcf.gz'), emit: vcf
    path 'versions.yml'                    , emit: versions

    script:
    def prefix = "${meta.id}.${meta.scenario}"
    // --fill-missing-a2 replaces every missing call by A2/A2 (the major allele); it is a
    // non-imputation baseline, not a genotype imputation method.
    """
    plink --vcf $masked --double-id --fill-missing-a2 --make-bed --out filled
    plink --bfile filled --recode vcf-iid bgz --out ${prefix}.naive

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(plink --version | sed 's/PLINK v//; s/ .*//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${meta.scenario}.naive.vcf.gz
    echo '"${task.process}": {plink: stub}' > versions.yml
    """
}
