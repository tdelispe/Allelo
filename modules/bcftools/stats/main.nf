process BCFTOOLS_STATS {
    tag "$meta.id"
    label 'process_low'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path('*.bcftools_stats.txt'), emit: stats
    path 'versions.yml'                          , emit: versions

    script:
    """
    bcftools stats $vcf > ${meta.id}.bcftools_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.bcftools_stats.txt
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
