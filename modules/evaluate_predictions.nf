process EVALUATE_PREDICTIONS {

    publishDir "${params.results_dir}/evaluation", mode: 'copy'

    input:
    tuple val(prediction_folders), path(truth_file), val(outdir_name)

    output:
    path "evaluation_*"

    script:

    """
    Rscript ${projectDir}/scripts/evaluate_predictions.R \
        --truth   ${truth_file} \
        --prediction_folders  ${prediction_folders} \
        --outdir evaluation_${outdir_name}
    """
}
