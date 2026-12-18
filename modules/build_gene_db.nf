process BUILD_GENE_DATABASE {

    tag "build_gene_db"

    // Publish to the parent so the directory lands at params.norm_db
    publishDir "${file(params.norm_db).parent}", mode: 'copy'

    input:
    val database_name

    output:
    path "${database_name}", emit: db

    script:
    """
    python ${projectDir}/scripts/build_gene_db.py --output_dir ${database_name}
    """
}
