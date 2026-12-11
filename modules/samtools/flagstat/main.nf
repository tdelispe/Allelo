process SAMTOOLS_FLAGSTAT {
    tag "$meta.id"
    label 'process_low'

    conda 'bioconda::samtools=1.21'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path('*.flagstat'), emit: flagstat
    path 'versions.yml'                , emit: versions

    script:
    """
    samtools flagstat -@ $task.cpus $bam > ${meta.id}.flagstat

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.flagstat
    echo '"${task.process}": {samtools: stub}' > versions.yml
    """
}
