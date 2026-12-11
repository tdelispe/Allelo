process BCFTOOLS_MPILEUP_CALL {
    tag "$meta.id"
    label 'process_medium'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h3a4d415_1'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path('*.vcf.gz'), path('*.vcf.gz.tbi'), emit: vcf
    path 'versions.yml'                                    , emit: versions

    script:
    def prefix       = meta.id
    def args_mpileup = task.ext.args_mpileup ?: '--max-depth 1000 --annotate FORMAT/AD,FORMAT/DP'
    def args_call    = task.ext.args_call    ?: '--multiallelic-caller --variants-only'
    """
    bcftools mpileup \\
        $args_mpileup \\
        --fasta-ref $fasta \\
        $bam \\
    | bcftools call \\
        $args_call \\
        --threads $task.cpus \\
        --output-type z \\
        --output ${prefix}.vcf.gz

    bcftools index --tbi ${prefix}.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
