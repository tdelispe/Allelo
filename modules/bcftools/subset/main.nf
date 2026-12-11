process BCFTOOLS_SUBSET {
    tag "$meta.id:$meta.set"
    label 'process_low'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), path(vcf), path(samples)

    output:
    tuple val(meta), path('*.subset.vcf.gz'), emit: vcf
    path 'versions.yml'                     , emit: versions

    script:
    """
    bcftools view \\
        --samples-file $samples \\
        --output-type z \\
        --output ${meta.id}.${meta.set}.subset.vcf.gz \\
        $vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${meta.set}.subset.vcf.gz
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
