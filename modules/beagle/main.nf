process BEAGLE {
    tag "$meta.id:$meta.scenario"
    label 'process_high'

    conda 'bioconda::beagle=5.4_29Oct24.c8e'
    container 'quay.io/biocontainers/beagle:5.4_29Oct24.c8e--hdfd78af_0'

    input:
    tuple val(meta), path(reference), path(target), path(genetic_map)

    output:
    tuple val(meta), path('*.beagle.vcf.gz'), emit: vcf
    tuple val(meta), path('*.beagle.log')   , emit: log
    path 'versions.yml'                     , emit: versions

    script:
    def prefix = "${meta.id}.${meta.scenario}"
    def mem    = task.memory.toGiga()
    """
    beagle -Xmx${mem}g \\
        ref=$reference \\
        gt=$target \\
        map=$genetic_map \\
        out=${prefix}.beagle \\
        impute=true \\
        gp=true \\
        nthreads=$task.cpus \\
        seed=${params.seed}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        beagle: 5.4_29Oct24.c8e
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${meta.scenario}.beagle.vcf.gz ${meta.id}.${meta.scenario}.beagle.log
    echo '"${task.process}": {beagle: stub}' > versions.yml
    """
}
