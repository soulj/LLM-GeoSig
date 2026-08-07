process DOWNLOAD_HF_DATASET {
    tag "${name}"
    publishDir "${params.datasets_dir}", mode: 'copy'

    input:
    tuple val(name), val(url)

    output:
    tuple val(name), path("${name}")

    script:
    """
    export HF_HOME=\${PWD}/.hf_cache
    export HUGGINGFACE_HUB_CACHE=\${PWD}/.hf_cache
    mkdir -p \${PWD}/.hf_cache
    mkdir -p ${name}

    export HF_TOKEN=\${HF_TOKEN}

    hf download ${url} \
        --repo-type dataset \
        --local-dir ${name}
    """
}
