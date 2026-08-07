process PREPARE_CONSENSUS {

    tag "${dataset_name}"

    publishDir "${params.results_dir}/consensus", mode: 'copy'

    input:
    tuple val(dataset_name), path(prediction_dirs)
    path curated
    path series_inventory
    path gene_annotation

    output:
    path "metadata_${dataset_name}.tsv", emit: metadata_file

    script:
    def folders = prediction_dirs.collect { it.toString() }.join(',')
    def curated_files = curated.collect { it.toString() }.join(',')
    def curated_arg = curated_files ? "--curated ${curated_files}" : ""
    // The inventory is only read to pick the RNA-seq series of the curated files
    def inventory_arg = curated_files ? "--series_inventory ${series_inventory}" : ""
    def labels_arg = params.model_labels ? "--model_labels \"${params.model_labels}\"" : ""
    """
    Rscript ${projectDir}/scripts/prepare_consensus.R \\
        --prediction_folder ${folders} \\
        ${curated_arg} \\
        ${inventory_arg} \\
        --gene_annotation ${gene_annotation} \\
        ${labels_arg} \\
        --output metadata_${dataset_name}.tsv
    """
}
