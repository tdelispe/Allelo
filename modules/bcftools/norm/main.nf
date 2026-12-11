process BCFTOOLS_NORM {
    tag "$meta.id"
    label 'process_low'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path('*.norm.vcf.gz'), path('*.norm.vcf.gz.tbi'), emit: vcf
    path 'versions.yml'                                              , emit: versions

    script:
    def prefix = meta.id
    // -m -any : split multiallelic sites into one record per ALT allele
    // -c x    : drop records whose REF does not match the reference FASTA
    def args   = task.ext.args ?: '--multiallelics -any --check-ref x'
    """
    bcftools norm \\
        $args \\
        --fasta-ref $fasta \\
        --threads $task.cpus \\
        --output-type z \\
        --output ${prefix}.norm.vcf.gz \\
        $vcf

    bcftools index --tbi ${prefix}.norm.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.norm.vcf.gz ${meta.id}.norm.vcf.gz.tbi
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
