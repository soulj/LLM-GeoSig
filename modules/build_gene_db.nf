process BUILD_GENE_DATABASE {

    tag "build_gene_db"

    // Publishing to the parent puts the built directory at params.norm_db itself,
    // which is where NORMALISE_GENES looks for it.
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
