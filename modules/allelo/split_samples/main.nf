process SPLIT_SAMPLES {
    tag "$meta.id"
    label 'process_low'

    conda 'conda-forge::python=3.12.9'
    container 'allelo-python:0.1.0'

    input:
    tuple val(meta), path(vcf)
    path sample_metadata

    output:
    tuple val(meta), path('*.reference.txt'), path('*.target.txt'), emit: lists
    tuple val(meta), path('*.sample_groups.tsv')                  , emit: groups
    tuple val(meta), path('*.split_summary.tsv')                  , emit: summary
    path 'versions.yml'                                           , emit: versions

    script:
    """
    split_samples.py \\
        --vcf $vcf \\
        --metadata $sample_metadata \\
        --target-fraction ${params.target_fraction} \\
        --seed ${params.seed} \\
        --prefix ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.reference.txt ${meta.id}.target.txt ${meta.id}.sample_groups.tsv ${meta.id}.split_summary.tsv
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
