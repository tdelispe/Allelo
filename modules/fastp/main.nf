process FASTP {
    tag "$meta.id"
    label 'process_medium'

    // Same tool version for both profiles (see README "Design decisions").
    // The container tag follows the BioContainers convention <version>--<conda build>.
    conda 'bioconda::fastp=1.4.0'
    container 'biocontainers/fastp:1.4.0--h43da1c4_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.trim.fastq.gz'), emit: reads
    tuple val(meta), path('*.json')         , emit: json
    tuple val(meta), path('*.html')         , emit: html
    path 'versions.yml'                     , emit: versions

    script:
    def prefix = meta.id
    def args   = task.ext.args ?: ''
    def input  = meta.single_end ? "--in1 ${reads}" : "--in1 ${reads[0]} --in2 ${reads[1]}"
    def output = meta.single_end ? "--out1 ${prefix}.trim.fastq.gz"
                                 : "--out1 ${prefix}_1.trim.fastq.gz --out2 ${prefix}_2.trim.fastq.gz"
    def extra  = meta.single_end ? '' : '--detect_adapter_for_pe'
    """
    fastp \\
        $input \\
        $output \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html \\
        --thread $task.cpus \\
        $extra \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e 's/fastp //g')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    touch ${prefix}_1.trim.fastq.gz ${prefix}_2.trim.fastq.gz ${prefix}.fastp.json ${prefix}.fastp.html
    echo '"${task.process}": {fastp: stub}' > versions.yml
    """
}
