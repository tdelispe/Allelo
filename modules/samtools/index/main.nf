process SAMTOOLS_INDEX {
    tag "$meta.id"
    label 'process_low'

    conda 'bioconda::samtools=1.21'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path(bam), path('*.bai'), emit: bam_bai
    path 'versions.yml'                      , emit: versions

    script:
    """
    samtools index -@ $task.cpus $bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${bam}.bai
    echo '"${task.process}": {samtools: stub}' > versions.yml
    """
}
