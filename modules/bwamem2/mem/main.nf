process BWAMEM2_MEM {
    tag "$meta.id"
    label 'process_high'

    // NB: the bwa-mem2 2.3 binary still prints '2.2.1' (upstream did not bump it), so the
    // version reported in versions.yml is the pinned conda/container version below.
    conda 'bioconda::bwa-mem2=2.3'
    container 'biocontainers/bwa-mem2:2.3--he70b90d_0'

    input:
    tuple val(meta) , path(reads)
    tuple val(meta2), path(index)

    output:
    tuple val(meta), path('*.sam'), emit: sam
    path 'versions.yml'           , emit: versions

    script:
    def prefix = meta.id
    // The index files all start with the FASTA name; take it from any '.amb' file.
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
