process DOWNLOAD_MODEL {
    tag "$model"
    // storeDir skips the download if the model is already here
    storeDir "${params.models_dir}"

    input:
    val model

    output:
    path "${model}"

    script:
    """
    export HF_HOME=\${PWD}/.hf_cache
    export HUGGINGFACE_HUB_CACHE=\${PWD}/.hf_cache
    mkdir -p \${PWD}/.hf_cache
    mkdir -p ${model}

    export HF_TOKEN=\${HF_TOKEN}

    hf download ${model} \
        --local-dir ${model} \
    """
}
