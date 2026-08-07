process DOWNLOAD_RNASEQ_COUNTS {
    tag "${metadata_file.baseName}"
    maxForks 1

    // Only the count matrices belong in the shared cache. The metadata file is
    // an input carried through the output tuple, not something to republish
    publishDir "${counts_dir}", mode: 'copy', pattern: '*_raw_counts*.tsv'

    input:
    path metadata_file
    val counts_dir

    output:
    tuple path(metadata_file), path("*.tsv"), emit: count_files

    script:
    """
    bash ${projectDir}/scripts/download_rnaseq_counts.sh ${metadata_file} . "${counts_dir}"

    # find rather than a glob so an empty result isn't an error
    find . -maxdepth 1 -name "*.gz" -exec gunzip {} +
    """
}
