process DOWNLOAD_GENE_DATABASE {

    tag "download_gene_db"

    // Publishing to the parent puts the downloaded directory at params.norm_db itself,
    // which is where NORMALISE_GENES looks for it.
    publishDir "${file(params.norm_db).parent}", mode: 'copy'

    input:
    val database_name
    val url

    output:
    path "${database_name}", emit: db

    script:
    // The download container has no curl/unzip, so fetch and unpack with python.
    // The zip holds a single directory, renamed here to match params.norm_db.
    """
    python -c "
import urllib.request, zipfile
urllib.request.urlretrieve('${url}', 'db.zip')
zipfile.ZipFile('db.zip').extractall('unpacked')
"
    mv unpacked/* ${database_name}
    rm -rf db.zip unpacked
    """
}
