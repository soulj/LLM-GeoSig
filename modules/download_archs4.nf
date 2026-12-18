process DOWNLOAD_ARCHS4_DATA {

    tag "${file(url).name}"

    // The h5 is ~62 GB, so move rather than copy it out of work/
    publishDir "${params.archs4_dir}", mode: 'move'

    input:
    val url
    val ensembl_entrez_url

    output:
    path "${file(url).name}", emit: h5
    path "${file(ensembl_entrez_url).name}", emit: ensembl_entrez
    path "archs4_version.txt", emit: version

    script:
    // ARCHS4 only has Ensembl IDs, so also fetch Ensembl's Entrez links
    """
    python -c "
import urllib.request
urllib.request.urlretrieve('${url}', '${file(url).name}')
urllib.request.urlretrieve('${ensembl_entrez_url}', '${file(ensembl_entrez_url).name}')
"
    python -c "
import h5py
info = h5py.File('${file(url).name}', 'r')['meta/info']
print('version', info['version'][()].decode(), sep='\\t')
print('creation_date', info['creation-date'][()].decode(), sep='\\t')
print('url', '${url}', sep='\\t')
" > archs4_version.txt
    """
}
