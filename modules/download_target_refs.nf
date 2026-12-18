process DOWNLOAD_TARGET_REFERENCES {

    tag "download_target_refs"

    // Publish to the parent so the directory lands at params.target_refs
    publishDir "${file(params.target_refs).parent}", mode: 'copy'

    input:
    val refs_name
    val hgnc_url
    val mirbase_url
    val circbase_url
    path circatlas_zip

    output:
    path "${refs_name}", emit: refs

    script:
    // circAtlas has no stable URL, so its zip is passed in ([] if absent)
    """
    mkdir ${refs_name}
    python -c "
import urllib.request, zipfile
urllib.request.urlretrieve('${hgnc_url}', '${refs_name}/hgnc_complete_set.txt')
urllib.request.urlretrieve('${mirbase_url}', '${refs_name}/hsa.gff3')
urllib.request.urlretrieve('${circbase_url}', '${refs_name}/hsa_hg19_circRNA.txt')
if '${circatlas_zip}':
    zipfile.ZipFile('${circatlas_zip}').extractall('${refs_name}')
"
    """
}
