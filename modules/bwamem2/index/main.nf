process BWAMEM2_INDEX {
    tag "$meta.id"
    label 'process_medium'

    // The bwa-mem2 2.3 binary reports version 2.2.1; versions.yml records the pinned version.
    conda 'bioconda::bwa-mem2=2.3'
    container 'quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path('bwamem2'), emit: index
    path 'versions.yml'             , emit: versions

    script:
    """
    mkdir bwamem2
    bwa-mem2 index -p bwamem2/${fasta.name} $fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: 2.3
    END_VERSIONS
    """

    stub:
    """
    mkdir bwamem2
    touch bwamem2/${fasta.name}.{0123,amb,ann,bwt.2bit.64,pac}
    echo '"${task.process}": {bwa-mem2: stub}' > versions.yml
    """
}
