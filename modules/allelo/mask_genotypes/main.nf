process MASK_GENOTYPES {
    tag "$meta.id:$meta.scenario"
    label 'process_low'

    conda 'conda-forge::python=3.12.9'
    container 'allelo-python:0.1.0'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path('*.masked.vcf.gz')      , emit: masked
    tuple val(meta), path('*.typed.vcf.gz')       , emit: typed
    tuple val(meta), path('*.mask_summary.tsv')   , emit: summary
    path 'versions.yml'                           , emit: versions

    script:
    def prefix = "${meta.id}.${meta.scenario}"
    """
    mask_genotypes.py \\
        --vcf $vcf \\
        --scenario ${meta.scenario} \\
        --fraction ${params.mask_fraction} \\
        --keep-fraction ${params.array_keep_fraction} \\
        --array-min-maf ${params.array_min_maf} \\
        --seed ${params.seed} \\
        --prefix $prefix

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${meta.scenario}.{masked.vcf.gz,typed.vcf.gz,mask_summary.tsv}
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
