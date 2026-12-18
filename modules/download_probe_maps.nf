process DOWNLOAD_PROBE_MAPS {

    publishDir "${file(params.array_probe_map).parent}", mode: 'copy'

    input:
    path chips
    val mart_url
    val ensembl_entrez_url
    path genes

    output:
    path "${file(params.array_probe_map).name}", emit: probe_map

    script:
    // The download container has no curl
    """
    python -c "import urllib.request; urllib.request.urlretrieve('${ensembl_entrez_url}', 'ensembl_entrez.tsv.gz')"
    python ${projectDir}/scripts/build_probe_maps.py \
        --chips          ${chips} \
        --mart_url       "${mart_url}" \
        --ensembl_entrez ensembl_entrez.tsv.gz \
        --genes          ${genes} \
        --out            ${file(params.array_probe_map).name}
    """
}
