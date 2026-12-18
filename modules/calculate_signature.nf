process CALCULATE_SIGNATURE {

    tag "${sig_id} ${source}"
    publishDir "${params.results_dir}/signatures/${source}"

    input:
    tuple val(sig_id), val(source), val(data_type), path(metadata), path(counts)

    output:
    path "**/*.txt", emit: results, optional: true


    script:

    """
    Rscript ${projectDir}/scripts/calculate_signature.R \
        --sig_id    "${sig_id}" \
        --metadata  "${metadata}" \
        --counts    "${counts}" \
        --data_type "${data_type}" \
        --out_dir   .
    """
}
