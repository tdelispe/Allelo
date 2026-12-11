process MULTIQC {
    label 'process_low'

    conda 'bioconda::multiqc=1.35'
    container 'quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2'

    input:
    path multiqc_files, stageAs: '?/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_report_data', emit: data
    path 'versions.yml'       , emit: versions

    script:
    """
    multiqc --force --filename multiqc_report .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/multiqc, version //')
    END_VERSIONS
    """

    stub:
    """
    mkdir multiqc_report_data; touch multiqc_report.html
    echo '"${task.process}": {multiqc: stub}' > versions.yml
    """
}
