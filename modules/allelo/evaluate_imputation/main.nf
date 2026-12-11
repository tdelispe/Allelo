process EVALUATE_IMPUTATION {
    tag "$meta.id:$meta.scenario"
    label 'process_medium'

    conda 'conda-forge::python=3.12.9'
    container 'allelo-python:0.1.0'

    input:
    tuple val(meta), path(truth), path(masked), path(beagle), path(naive), path(reference), path(groups)

    output:
    tuple val(meta), path('*.accuracy_by_maf.tsv')       , emit: by_maf
    tuple val(meta), path('*.accuracy_by_population.tsv'), emit: by_population
    tuple val(meta), path('*.accuracy_overall.tsv')      , emit: overall
    tuple val(meta), path('*.sites.tsv')                 , emit: sites
    tuple val(meta), path('*.matrix.tsv.gz')             , emit: matrix
    path 'versions.yml'                                  , emit: versions

    script:
    def prefix = "${meta.id}.${meta.scenario}"
    """
    evaluate_imputation.py \\
        --truth $truth \\
        --masked $masked \\
        --beagle $beagle \\
        --naive $naive \\
        --reference $reference \\
        --sample-groups $groups \\
        --region ${meta.id} \\
        --scenario ${meta.scenario} \\
        --prefix $prefix

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${meta.scenario}.{accuracy_by_maf.tsv,accuracy_by_population.tsv,accuracy_overall.tsv,sites.tsv,matrix.tsv.gz}
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
