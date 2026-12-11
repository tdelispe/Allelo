process BWAMEM2_MEM {
    tag "$meta.id"
    label 'process_high'

    // The bwa-mem2 2.3 binary reports version 2.2.1; versions.yml records the pinned version.
    conda 'bioconda::bwa-mem2=2.3'
    container 'quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0'

    input:
    tuple val(meta) , path(reads)
    tuple val(meta2), path(index)

    output:
    tuple val(meta), path('*.sam'), emit: sam
    path 'versions.yml'           , emit: versions

    script:
    def prefix = meta.id
    // The index prefix is the path of the .amb file without its extension.
    """
    INDEX=\$(find -L ./ -name "*.amb" | sed 's/\\.amb\$//')

    bwa-mem2 mem \\
        -t $task.cpus \\
        -R '@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA' \\
        \$INDEX \\
        $reads \\
        > ${prefix}.sam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: 2.3
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sam
    echo '"${task.process}": {bwa-mem2: stub}' > versions.yml
    """
}
