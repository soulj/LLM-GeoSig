process NORMALISE_CELLLINES {

    tag "${results_dir.name}"

    publishDir "${params.cellline_normalised_dir}", mode: 'copy'

    input:
    tuple val(dataset_name), path(results_dir), val(ground_truth)
    path efo_cache, stageAs: '.cache'

    output:
    tuple val(dataset_name), path("cellline_${results_dir.name}"), val(ground_truth), emit: normalised_results

    script:
    def outdir = "cellline_${results_dir.name}"
    // Outside work/ so partial output survives a killed run
    def ckptdir = "${params.cellline_checkpoint_dir}/${outdir}"
    """
    export PYTHONNOUSERSITE=1
    # \$HOME is read-only inside the container, so send pystow/bioregistry writes elsewhere
    export HOME=\$PWD
    export PYSTOW_HOME=\$PWD/.pystow

    mkdir -p ${outdir} ${ckptdir}

    python ${projectDir}/scripts/normalise_celllines.py \
        --input-dir ${results_dir} \
        --output-dir ${outdir} \
        --checkpoint-dir ${ckptdir} \
        --ontologies ${params.cellline_ontologies} \
        --cache-folder .cache \
        --min-score ${params.cellline_min_score} \
        --candidate-floor ${params.cellline_candidate_floor} \
        --candidate-topk ${params.cellline_candidate_topk} \
        --mapper ${params.cellline_mapper} \
        --term-type ${params.cellline_term_type} \
        --use-cache yes
    """
}
