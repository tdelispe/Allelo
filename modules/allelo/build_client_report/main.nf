process BUILD_CLIENT_REPORT {
    label 'process_low'

    conda 'conda-forge::python=3.12.9'
    container 'allelo-python:0.1.0'

    input:
    path 'input/*'
    path regions
    path traits

    output:
    path 'client_report_*.html', emit: reports
    path 'versions.yml'        , emit: versions

    script:
    """
    build_client_report.py \\
        --indir input \\
        --regions $regions \\
        --traits $traits \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch client_report_EUR.html
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
