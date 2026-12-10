process SAMTOOLS_MARKDUP {
    tag "$meta.id"
    label 'process_medium'

    conda 'bioconda::samtools=1.21'
    container 'biocontainers/samtools:1.21--h96c455f_1'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path('*.markdup.bam')  , emit: bam
    tuple val(meta), path('*.markdup.stats'), emit: stats
    path 'versions.yml'                     , emit: versions

    script:
    def prefix = meta.id
    def args   = task.ext.args ?: ''
    // markdup needs mate information: name-sort -> fixmate -m -> coordinate-sort -> markdup.
    // Pipes keep the intermediate files off disk.
    """
    samtools sort -n -@ $task.cpus -T ${prefix}.nsort -u $bam \\
        | samtools fixmate -m -u - - \\
        | samtools sort -@ $task.cpus -T ${prefix}.csort -u - \\
        | samtools markdup $args -@ $task.cpus -f ${prefix}.markdup.stats - ${prefix}.markdup.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.markdup.bam ${meta.id}.markdup.stats
    echo '"${task.process}": {samtools: stub}' > versions.yml
    """
}
