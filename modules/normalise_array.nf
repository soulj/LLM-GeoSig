process NORMALISE_ARRAY {
    tag "${raw_dir.name}"

    publishDir "${counts_dir}", mode: 'copy'

    input:
    path raw_dir
    path chips
    path probe_map
    val counts_dir

    output:
    path "*_array*", emit: array_files, optional: true

    script:
    """
    Rscript ${projectDir}/scripts/normalise_array.R \
        --raw_dir   ${raw_dir} \
        --chips     ${chips} \
        --probe_map ${probe_map} \
        --out_dir   .
    """
}
