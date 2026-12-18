process CONFIRM_CELLLINES {

    tag "${results_dir.name}"

    publishDir "${params.cellline_normalised_dir}", mode: 'copy'

    input:
    tuple val(dataset_name), path(results_dir), val(ground_truth), path(dataset_dir, stageAs: 'geo_dataset')
    path confirm_model, stageAs: 'staged_confirm_model/*'

    output:
    tuple val(dataset_name), path("confirmed_${results_dir.name}"), val(ground_truth), emit: normalised_results

    script:
    def model_name = confirm_model.name  // original filename, before staging
    def load_in_4bit = (model_name =~ /(?i)(magistral|20b|27b|30b)/) ? "yes" : "no"
    def outdir = "confirmed_${results_dir.name}"
    // Outside work/ so a killed run resumes without re-querying the model
    def ckptdir = "${params.cellline_checkpoint_dir}/${outdir}"
    """
    export TRITON_CACHE_DIR=${params.triton_cache}
    export HF_HOME=${params.hf_cache}
    export TRANSFORMERS_CACHE=${params.hf_cache}

    export UNSLOTH_DISABLE_AUTO_UPDATES=1
    export UNSLOTH_COMPILE_DISABLE=1
    export UNSLOTH_DISABLE_UPDATES=1

    export HF_HUB_OFFLINE=1
    export TRANSFORMERS_OFFLINE=1
    export HF_DATASETS_OFFLINE=1

    export PYTHONNOUSERSITE=1

    mkdir -p ${outdir} ${ckptdir}

    python ${projectDir}/scripts/confirm_celllines.py \
        --input-dir ${results_dir} \
        --output-dir ${outdir} \
        --checkpoint-dir ${ckptdir} \
        --model "${confirm_model}" \
        --dataset-path geo_dataset \
        --load-in-4bit "${load_in_4bit}" \
        --confirm "${params.cellline_confirm ? 'yes' : 'no'}"
    """
}
