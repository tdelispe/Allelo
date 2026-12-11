process BUILD_REPORT {
    label 'process_low'

    conda 'conda-forge::python=3.12.9 conda-forge::plotly=5.24.1'
    // Built from docker/report/Dockerfile (see README).
    container 'allelo-report:0.1.0'

    input:
    path 'input/*'
    path 'versions/*'
    path regions
    path traits

    output:
    path 'allelo_report.html'  , emit: report
    path 'accuracy_summary.tsv', emit: summary
    path 'versions.yml'        , emit: versions

    script:
    """
    build_report.py \\
        --indir input \\
        --versions-dir versions \\
        --regions $regions \\
        --traits $traits \\
        --mask-fraction ${params.mask_fraction} \\
        --out allelo_report.html \\
        --summary-out accuracy_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plotly: \$(python -c 'import plotly; print(plotly.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch allelo_report.html accuracy_summary.tsv
    echo '"${task.process}": {plotly: stub}' > versions.yml
    """
}
