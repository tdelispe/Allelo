process SAMTOOLS_SORT {
    tag "$meta.id"
    label 'process_medium'

    conda 'bioconda::samtools=1.21'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path('*.sorted.bam'), emit: bam
    path 'versions.yml'                  , emit: versions

    script:
    def prefix = meta.id
    def args   = task.ext.args ?: ''
    """
    samtools sort \\
        $args \\
        -@ $task.cpus \\
        -T ${prefix}.tmp \\
        -o ${prefix}.sorted.bam \\
        $sam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sorted.bam
    echo '"${task.process}": {samtools: stub}' > versions.yml
    """
}
