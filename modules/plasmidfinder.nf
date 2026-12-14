process plasmidfinder {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/plasmidfinder" }, mode: 'copy'

    input:
        tuple val(meta), path(reads)
    output:
        path("${meta.id}_plasmidfinder.json")

    script:
    """
    mkdir -p plasmidfinder_out
    python -m plasmidfinder -i ${reads[0]} ${reads[1]} -o plasmidfinder_out
    mv results_*.json ${meta.id}_plasmidfinder.json
    """
}
