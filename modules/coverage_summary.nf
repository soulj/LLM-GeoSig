process COVERAGE_SUMMARY {
    publishDir "${params.results_dir}/coverage", mode: 'copy'

    input:
    path accession_files
    path metadata_files
    val counts_dir
    val array_raw_dir
    val signatures_dir

    output:
    path "coverage*.tsv"

    script:
    """
    python ${projectDir}/scripts/coverage_summary.py \
        --accessions     ${accession_files} \
        --metadata       ${metadata_files} \
        --counts_dir     "${counts_dir}" \
        --array_raw_dir  "${array_raw_dir}" \
        --signatures_dir "${signatures_dir}"
    """
}
