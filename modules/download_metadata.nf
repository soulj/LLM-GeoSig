process DOWNLOAD_METADATA {
    tag "${dataset}"
    publishDir "$params.metadata_dir/${dataset}", mode: 'copy'

    input:
    tuple val(dataset), path(input_file), val(ground_truth)

    output:
    tuple val(dataset), path("${dataset}"), val(ground_truth), emit: metadata
    path("${dataset}/*.tsv")

    script:
    def cache_arg = params.metadata_cache_dir
        ? "--cache_dir ${params.metadata_cache_dir}/${dataset}/${dataset}"
        : ""
    """
    mkdir -p ${dataset}
    python ${projectDir}/scripts/download_metadata.py \
        --input  ${input_file} \
        --output ${dataset} \
        ${cache_arg}
    """
}
