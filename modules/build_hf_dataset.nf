process BUILD_HF_DATASET {

    tag "${dataset}"

    publishDir "${params.datasets_dir}", mode: 'copy'

    input:
    tuple val(dataset), path(metadata_dir, stageAs: "downloaded_metadata_dir"), val(ground_truth)
    path system_prompt
    path user_prompt

    output:
    tuple val(dataset), path("${dataset}"), val(ground_truth), emit: hf_dataset

    script:
    def training_opt = (dataset == "training") ? "--training" : ""
    def ground_truth_opt = ground_truth ? "--ground_truth_file ${ground_truth}" : ""
    """
    mkdir -p ${dataset}
    python ${projectDir}/scripts/build_hf_dataset.py \
        --metadata_dir ${metadata_dir} \
        --system_prompt_file ${system_prompt} \
        --user_prompt_file ${user_prompt} \
        --output_name ${dataset} \
        ${ground_truth_opt} \
        ${training_opt}
    """
}
