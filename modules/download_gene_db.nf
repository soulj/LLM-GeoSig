process DOWNLOAD_GENE_DATABASE {

    tag "download_gene_db"

    // Publish to the parent so the directory lands at params.norm_db
    publishDir "${file(params.norm_db).parent}", mode: 'copy'

    input:
    val database_name
    val url

    output:
    path "${database_name}", emit: db

    script:
    // The download container has no curl/unzip, so use python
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
