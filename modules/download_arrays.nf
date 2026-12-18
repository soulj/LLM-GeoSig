process DOWNLOAD_ARRAYS {
    tag "${accession_file.baseName}"
    maxForks 1

    // CEL files can add up to many GB, so move rather than copy them out of work/
    publishDir "${array_raw_dir}", mode: 'move'

    input:
    path accession_file
    path chips
    val array_raw_dir

    output:
    path "GSE*", type: 'dir', emit: raw_dirs, optional: true

    script:
    """
    python ${projectDir}/scripts/download_arrays.py \
        --accessions ${accession_file} \
        --out_dir    . \
        --cache_dir  "${array_raw_dir}" \
        --chips      ${chips}
    """
}
