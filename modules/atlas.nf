// Atlas from the model annotations: gene-name rules, atlas input, signatures and the
// twelve atlas builds. Starts from the CONFIRM_CELLLINES output of each source and model,
// the last step that calls a model, so everything here is deterministic.

process ATLAS_NAME_RULES {
    tag "${dataset} ${model}"

    input:
    tuple val(dataset), val(model), path(confirmed)
    path target_refs
    path series_text

    output:
    path "${dataset}__${model}.fixed.tar.gz", emit: archive

    script:
    """
    mkdir in
    tar -xzf ${confirmed} -C in
    python3 ${projectDir}/scripts/apply_gene_name_rules.py --input-dir in/confirmed_* \\
        --output-dir fixed/${dataset}__${model} --target-refs ${target_refs} \\
        --series-text ${series_text} --dataset ${dataset}
    tar -czf ${dataset}__${model}.fixed.tar.gz -C fixed ${dataset}__${model}
    """
}

process ATLAS_INPUT {
    publishDir "${params.atlas_dir}/atlas_input", mode: 'copy'

    input:
    path archives
    path inputs
    path output_tokens

    output:
    path "atlas_input.tsv", emit: input
    path "atlas_input_dropped.tsv"
    path "series_models.tsv", emit: series_models

    script:
    """
    mkdir fixed
    for a in ${archives}; do tar -xzf \$a -C fixed; done
    Rscript ${projectDir}/atlas/build_atlas_input.R out=atlas_input.tsv truth_dir=${inputs} \\
        postsep_truth=${inputs}/curated_postsep2025.groundtruth.txt \\
        efo_fill=${inputs}/cellline_efo_fill.tsv inventory=${inputs}/all_data.txt \\
        array_series=${inputs}/array_series.tsv \\
        identical_profiles=${inputs}/identical_profiles.tsv \\
        gene_annotation=${inputs}/Human.GRCh38.p13.annot.tsv \\
        output_tokens=${output_tokens} fixed/*
    python3 ${projectDir}/atlas/series_models.py series_models.tsv fixed/*
    """
}

// One task per batch of series and source, so a run makes hundreds of tasks, not tens of
// thousands. A task gets only its own groups, as text, so a change elsewhere in the atlas
// input leaves its cached result valid. Writes one archive of signature files and QC.
process ATLAS_SIGNATURES {
    tag "${source} ${batch}"
    publishDir "${params.atlas_dir}/signatures/${source}", mode: 'copy'

    input:
    tuple val(source), val(data_type), val(batch), val(groups), path(counts)

    output:
    tuple val(source), path("${source}_${batch}.tar.gz"), emit: archive

    script:
    """
    cat > groups.tsv <<'END_OF_GROUPS'
${groups}
END_OF_GROUPS
    mkdir out
    tail -n +2 groups.tsv | cut -f1,5 | while read sig accession; do
        Rscript ${projectDir}/scripts/calculate_signature.R --sig_id "\$sig" --metadata groups.tsv \\
            --counts \$(ls \${accession}${params.atlas_count_patterns[source]} | head -1) \\
            --data_type ${data_type} --out_dir out || echo "\$sig" >> out/failed.txt
    done
    tar -czf ${source}_${batch}.tar.gz -C out .
    """
}

// What each build was made from, copied into the metadata of every build
process ATLAS_PROVENANCE {
    input:
    path manifest
    path md5sums
    path output_tokens
    path atlas_input
    val run_info

    output:
    path "provenance.tsv"

    script:
    """
    cat > provenance.tsv <<'END_OF_INFO'
${run_info}
END_OF_INFO
    for f in ${manifest} ${md5sums} ${output_tokens} ${atlas_input}; do
        printf "md5_%s\\t%s\\n" \$f \$(md5sum \$f | cut -d' ' -f1) >> provenance.tsv
    done
    """
}

process ATLAS_BUILD {
    tag "${atlas}"
    // Builds go into the same folder, and each writes the shared gene annotation
    publishDir "${params.atlas_dir}/se_objects", mode: 'copy', overwrite: true

    input:
    tuple val(atlas), val(source), path(archives)
    path atlas_input
    path series_models
    path inputs
    path counts_dir
    path provenance

    output:
    path "out/*", emit: files
    path "signature_qc_${source}.tsv"

    script:
    def array_json = atlas == "geo_array" ? "array_json=${counts_dir}" : ""
    """
    python3 ${projectDir}/atlas/collect_signatures.py sigs signature_qc_${source}.tsv ${source} ${archives}
    Rscript ${projectDir}/atlas/make-data.R atlas=${atlas} signature_metadata=${atlas_input} \\
        gene_annotation=${inputs}/Human.GRCh38.p13.annot.tsv signatures=sigs \\
        signature_qc=signature_qc_${source}.tsv paralogs=${inputs}/ensembl_paralogs.tsv \\
        series_models=${series_models} ${array_json} provenance=${provenance} out=out
    """
}
