process EXTRACT_ARCHS4_COUNTS {
    tag "${accession_file.baseName}"

    publishDir "${counts_dir}", mode: 'copy'

    input:
    path accession_file
    path h5
    path ensembl_entrez
    path genes
    val counts_dir

    output:
    path "*.tsv.gz", emit: count_files, optional: true
    path "archs4_ensembl_entrez.tsv", emit: mapping

    script:
    """
    export HDF5_USE_FILE_LOCKING=FALSE
    python ${projectDir}/scripts/extract_archs4_counts.py \
        --accessions     ${accession_file} \
        --h5             ${h5} \
        --ensembl_entrez ${ensembl_entrez} \
        --genes          ${genes} \
        --cache_dir      "${counts_dir}"
    """
}
