process DOWNLOAD_RNASEQ_COUNTS {
    tag "${accession_file.baseName}"
    maxForks 1

    publishDir "${counts_dir}", mode: 'copy'

    input:
    path accession_file
    val counts_dir

    output:
    path "*.tsv.gz", emit: count_files, optional: true

    script:
    """
    bash ${projectDir}/scripts/download_rnaseq_counts.sh ${accession_file} . "${counts_dir}"
    """
}
