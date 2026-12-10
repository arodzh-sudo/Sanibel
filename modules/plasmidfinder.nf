process plasmidfinder {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/plasmidfinder" }, mode: 'copy'

    input:
        tuple val(meta), path(reads)
    output:
        path("plasmidfinder_out/")

    script:
    """
    mkdir -p plasmidfinder_out
    python -m plasmidfinder -i ${reads[0]} ${reads[1]} -o plasmidfinder_out
    """
}
