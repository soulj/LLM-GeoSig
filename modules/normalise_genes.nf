process NORMALISE_GENES {

    tag "${model}"

    publishDir "${params.normalised_dir}", mode: 'copy'

    input:
    tuple path(results_dir), path(model), path(dataset), val(dataset_name), val(ground_truth)
    path normalisation_model, stageAs: 'staged_norm_model/*'
    path gene_db
    path target_refs
    val top_k

    output:
    tuple val(dataset_name), path("normalised_results_*"), val(ground_truth), emit: normalised_results

    script:

    def norm_model_name = normalisation_model.name  // original filename, before staging
    def load_in_4bit = (
        norm_model_name =~ /(?i)(magistral|20b|27b|30b)/
    ) ? "yes" : "no"

    def model_name = model.getName()
    def outdir = "normalised_results_${model_name}_${dataset_name}"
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

    mkdir -p ${outdir}



    python ${projectDir}/scripts/normalise_genes.py \
        --input-dir ${results_dir} \
        --output-dir $outdir \
        --model "${normalisation_model}" \
        --gene-db ${gene_db} \
        --target-refs ${target_refs} \
        --dataset-path ${dataset} \
        --top-k ${top_k} \
        --load-in-4bit "${load_in_4bit}"
    """
}
