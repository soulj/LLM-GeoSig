process DOWNLOAD_GENE_ANNOTATION {

    publishDir "${params.metadata_dir}", mode: 'copy'

    input:
    val annotation_name
    val annotation_url

    output:
    path "${annotation_name}", emit: annotation

    script:
    // The download container has no wget/curl/gunzip, so fetch and unpack with
    // python (same approach as DOWNLOAD_GENE_DATABASE).
    """
    python -c "
import urllib.request, gzip, shutil
urllib.request.urlretrieve('${annotation_url}', 'annotation.tsv.gz')
with gzip.open('annotation.tsv.gz', 'rb') as f_in, open('${annotation_name}', 'wb') as f_out:
    shutil.copyfileobj(f_in, f_out)
"
    """
}
