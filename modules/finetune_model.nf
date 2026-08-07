process FINETUNE_MODEL {

    tag "seed:${seed}_rank:${rank}_lr:${lr}"

    publishDir "${params.finetuned_models_dir}", mode: 'copy'

    input:
    tuple path(model_dir), path(dataset), val(seed), val(rank), val(lr)

    output:
    path "finetune_*"

    script:

    def model_name   = model_dir.getBaseName()
    def dataset_name = dataset.getBaseName()
    def outdir = "finetune_${model_name}_${dataset_name}_seed${seed}_rank${rank}_lr${lr}"

    """

    mkdir -p ${outdir}

    export TRITON_CACHE_DIR=${params.triton_cache}
    export HF_HOME=${params.hf_cache}
    export TRANSFORMERS_CACHE=${params.hf_cache}

    python ${projectDir}/scripts/finetune.py \
        --model_name "${model_dir}" \
        --dataset "${dataset}" \
        --lora_rank ${rank} \
        --lora_alpha ${rank} \
        --learning_rate ${lr} \
        --seed ${seed} \
        --num_epochs 1 \
        --per_device_batch_size 1 \
        --gradient_accumulation_steps 1 \
        --load_in_4bit \
        --output_dir ${outdir}
    """
}
