process BCFTOOLS_FETCH_REGION {
    tag "$meta.id"
    label 'process_low'
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), val(url)

    output:
    tuple val(meta), path('*.region.vcf.gz'), emit: vcf
    path 'versions.yml'                     , emit: versions

    script:
    def prefix = meta.id
    """
    bcftools view \\
        --regions ${meta.chr}:${meta.start}-${meta.end} \\
        --output-type z \\
        --output ${prefix}.region.vcf.gz \\
        '$url'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.region.vcf.gz
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
