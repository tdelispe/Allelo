process EXTRACT_GENETIC_MAP {
    tag "$meta.id"
    label 'process_low'

    conda 'conda-forge::python=3.12.9'
    container 'allelo-python:0.1.0'

    input:
    val meta
    path genetic_map_zip

    output:
    tuple val(meta), path("*.map"), emit: map
    path 'versions.yml'           , emit: versions

    script:
    """
    extract_genetic_map.py --zip $genetic_map_zip --chr ${meta.chr} --out ${meta.id}.map

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.map
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
