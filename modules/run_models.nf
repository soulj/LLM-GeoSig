process RUN_MODELS {
    tag "${model.baseName}"
    publishDir "${params.results_dir}/predictions", pattern: 'results*', mode: 'copy'
    input:
    tuple path(model), path(dataset), val(dataset_name), val(ground_truth)
    output:
    tuple path("results_*"), path(model), path(dataset), val(dataset_name), val(ground_truth), emit: results
    script:
        def load_in_4bit = (
           model.toString() =~ /(?i)(magistral|20b|27b|30b)/
        ) ? "yes" : "no"
        def model_name   = model.getName()
        def keep_summary_flag = params.keepsummary ? "--keep-summary" : ""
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

    python ${projectDir}/scripts/run_models.py \
        --m "${model}" \
        --dataset "${dataset}" \
        --load-in-4bit "${load_in_4bit}" \
        --batch-size 1 \
        --output-dir results_${model_name}_${dataset_name} \
        --keep-title \
        ${keep_summary_flag}
    """
}
