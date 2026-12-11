process BCFTOOLS_FILTER {
    tag "$meta.id"
    label 'process_low'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path('*.filtered.vcf.gz'), path('*.filtered.vcf.gz.tbi'), emit: vcf
    path 'versions.yml'                                                      , emit: versions

    script:
    def prefix = meta.id
    // Retain records with QUAL >= params.min_qual and FORMAT/DP >= params.min_dp.
    def args   = task.ext.args ?: "--include 'QUAL>=${params.min_qual} && FORMAT/DP>=${params.min_dp}'"
    """
    bcftools filter \\
        $args \\
        --output-type z \\
        --output ${prefix}.filtered.vcf.gz \\
        $vcf

    bcftools index --tbi ${prefix}.filtered.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.filtered.vcf.gz ${meta.id}.filtered.vcf.gz.tbi
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
