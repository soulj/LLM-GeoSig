process CALCULATE_SIGNATURE {

    tag "$sig_id"
    publishDir "${params.results_dir}/signatures"

    input:
    tuple val(sig_id), path(metadata), val(counts_dir)

    output:
    path "**/*.txt", emit: results, optional: true


    script:

    """
    Rscript ${projectDir}/scripts/calculate_signature.R \
        --sig_id    "${sig_id}" \
        --metadata  "${metadata}" \
        --counts_dir "${counts_dir}" \
        --out_dir   .
    """
}
