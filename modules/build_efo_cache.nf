process BUILD_EFO_CACHE {

    tag "build_efo_cache"

    publishDir "${projectDir}", mode: 'copy'

    input:
    val ontologies
    val efo_url
    val cellosaurus_obo_url

    output:
    path ".cache", emit: efo_cache

    script:
    """
    # \$HOME is read-only inside the container, so send pystow/bioregistry writes elsewhere
    export HOME=\$PWD
    export PYSTOW_HOME=\$PWD/.pystow

    python ${projectDir}/scripts/build_efo_cache.py \
        --ontologies "${ontologies}" \
        --efo-url "${efo_url}" \
        --cellosaurus-obo-url "${cellosaurus_obo_url}"
    """
}
