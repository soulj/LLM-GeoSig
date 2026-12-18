nextflow.enable.dsl=2

// Directories and files
params.models_dir = "$projectDir/data/models"
params.metadata_dir = "$projectDir/data/metadata"
params.metadata_cache_dir = "$projectDir/data/metadata"
params.datasets_dir = "$projectDir/data/datasets"
params.results_dir = "$projectDir/results"
params.normalised_dir = "$projectDir/results/normalised"
params.finetuned_models_dir = "$projectDir/data/models/finetuned"
params.counts_dir = "$projectDir/data/counts"
params.accessions = null  // file(s) with an "accession" column, for PREFETCH_COUNTS, PREFETCH_ARRAYS and COVERAGE
params.sample_metadata_files = null  // sig_id/accession/sample files, for RUN_SIG and COVERAGE
params.sig_sources = null  // comma-separated MAKE_SIGNATURES sources to run, e.g. "archs4_rnaseq"; null runs them all
params.make_signatures = true  // false stops predict mode after PREPARE_METADATA (run RUN_SIG later)
params.archs4_dir = "$projectDir/data/archs4"
// Only the newest release is downloadable, as v2.latest, so DOWNLOAD_ARCHS4 records which one it got
params.archs4_url = "https://s3.dev.maayanlab.cloud/archs4/files/human_gene_v2.latest.h5"
// Ensembl's Entrez links for the release ARCHS4 is built on (v2.x uses Ensembl 107)
params.archs4_entrez_url = "https://ftp.ensembl.org/pub/release-107/tsv/homo_sapiens/Homo_sapiens.GRCh38.107.entrez.tsv.gz"
// Raw array files from GEO, fetched by PREFETCH_ARRAYS. Can get large, so may be best outside projectDir
params.array_raw_dir = "$projectDir/data/arrays"
params.array_chips = "$projectDir/assets/array_chips.tsv"
// Array probe maps come from the same Ensembl release as the ARCHS4 Entrez links
params.ensembl_mart_url = "https://ftp.ensembl.org/pub/release-107/mysql/ensembl_mart_107"
params.array_probe_map = "${params.archs4_dir}/ensembl107_array_probes.tsv.gz"


// Unsloth and HF caches
params.cache_dir = "${projectDir}/.cache"
params.triton_cache = "${params.cache_dir}/triton"
params.hf_cache     = "${params.cache_dir}/huggingface"

// Datasets
params.system_prompt = "$projectDir/data/prompts/system_prompt.txt"
params.user_prompt = "$projectDir/data/prompts/user_prompt.txt"
params.datasets = ""
params.metadata_map = params.containsKey('metadata_map') ? params.metadata_map : [:]

// Gene Normalisation
params.norm_model =  "$projectDir/data/models/Magistral-Small-2509"
params.norm_db =  "$projectDir/data/gene_database"
// Prebuilt snapshot of what BUILD_GENE_DB assembles from NCBI, fetched by DOWNLOAD_GENE_DB
params.gene_db_url = "https://www.dropbox.com/scl/fi/qbier39qjzr1lmys4jewd/gene_database.zip?rlkey=qux5d65f7sqtnmtpgq2orsbi7&dl=1"
// Reference files for the circRNA, miRNA and HGNC rules, fetched by DOWNLOAD_TARGET_REFS
params.target_refs = "$projectDir/data/target_refs"
params.hgnc_url = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
params.mirbase_url = "https://www.mirbase.org/download/hsa.gff3"
params.circbase_url = "http://www.circbase.org/download/hsa_hg19_circRNA.txt"
// circAtlas 3.0 human_bed_v3.0.zip, downloaded by hand from the circAtlas site. Optional.
params.circatlas_zip = "$projectDir/human_bed_v3.0.zip"

// Cell-line Normalisation (text2term -> EFO/CVCL)
params.efo_url               = "http://www.ebi.ac.uk/efo/efo.owl"
params.cellosaurus_obo_url   = "https://ftp.expasy.org/databases/cellosaurus/cellosaurus.obo"
params.cellline_ontologies   = "EFO,CVCL"  // cached acronyms matched against (CVCL = Cellosaurus)
params.efo_cache             = "$projectDir/.cache"         // produced by BUILD_EFO_CACHE
params.cellline_normalised_dir = "$projectDir/results/cellline_normalised"
params.cellline_min_score    = 0.8    // text2term score to auto-accept without the LLM
params.cellline_candidate_floor = 0.3 // min score for a candidate offered to the LLM stage
params.cellline_candidate_topk  = 5   // how many candidates to keep for the LLM stage
params.cellline_mapper       = "tfidf"
params.cellline_term_type    = "class"
params.cellline_confirm      = true   // run the local-LLM confirmation stage on pending terms
// Curated truth with cell_line_gt_efo_* columns, mapped by name as the filenames don't follow the convention
params.cellline_groundtruth  = [
    test:     "$projectDir/data/metadata/curated_test_clean.groundtruth.txt",
    training: "$projectDir/data/metadata/curated_training_updated.groundtruth.txt",
    postsep2025: "$projectDir/data/metadata/curated_postsep2025.groundtruth.txt"
]

// Restart state, outside work/ but under projectDir so the container can write it
params.cellline_checkpoint_dir = "$projectDir/results/cellline_checkpoints"

// finetuning
// Atlas from the model annotations (-entry ATLAS)
params.annotations = null  // the annotation bundle: confirmed/, inputs/ and output_tokens.tsv
params.atlas_dir = "$projectDir/results/atlas"
params.atlas_batches = 250  // signature tasks per source
params.allow_uncommitted = false  // ATLAS refuses a checkout with uncommitted changes to tracked files
params.atlas_count_patterns = [geo_counts: "_raw_counts_*.tsv*", archs4_rnaseq: "_archs4_counts.tsv*", geo_array: "_array.tsv*"]

params.seeds = [42, 12345]
params.learning_rates = [2e-4]
params.ranks = [16]

// Flags
params.download_models = false
params.prepare_dataset = true
params.keepsummary = false
// Models whose directory name matches this run in RUN_MODELS_VLLM rather than RUN_MODELS
params.vllm_models = '(?i)qwen3\\.8'
params.vllm_reasoning_effort = 'medium'
params.vllm_seed = 0
params.vllm_temperature = 0    // greedy, as RUN_MODELS (do_sample=False)



include { DOWNLOAD_MODEL } from './modules/download_models'
include { DOWNLOAD_METADATA } from './modules/download_metadata'
include { BUILD_HF_DATASET } from './modules/build_hf_dataset'
include { RUN_MODELS; RUN_MODELS_VLLM } from './modules/run_models'
include { NORMALISE_GENES } from './modules/normalise_genes'
include { NORMALISE_CELLLINES } from './modules/normalise_celllines'
include { CONFIRM_CELLLINES } from './modules/confirm_celllines'
include { BUILD_GENE_DATABASE } from './modules/build_gene_db'
include { DOWNLOAD_GENE_DATABASE } from './modules/download_gene_db'
include { DOWNLOAD_TARGET_REFERENCES } from './modules/download_target_refs'
include { BUILD_EFO_CACHE } from './modules/build_efo_cache'
include { FINETUNE_MODEL } from './modules/finetune_model'
include { DOWNLOAD_RNASEQ_COUNTS } from './modules/download_rnaseq_counts'
include { DOWNLOAD_ARCHS4_DATA } from './modules/download_archs4'
include { EXTRACT_ARCHS4_COUNTS } from './modules/extract_archs4_counts'
include { DOWNLOAD_ARRAYS } from './modules/download_arrays'
include { DOWNLOAD_PROBE_MAPS } from './modules/download_probe_maps'
include { NORMALISE_ARRAY } from './modules/normalise_array'
include { COVERAGE_SUMMARY } from './modules/coverage_summary'
include { DOWNLOAD_HF_DATASET } from './modules/download_hf_dataset'
include { EVALUATE_PREDICTIONS } from './modules/evaluate_predictions'
include { CALCULATE_SIGNATURE } from './modules/calculate_signature'
include { PREPARE_METADATA } from './modules/prepare_metadata'
include { ATLAS_NAME_RULES; ATLAS_INPUT; ATLAS_SIGNATURES; ATLAS_PROVENANCE; ATLAS_BUILD } from './modules/atlas'



workflow SETUP {

    models_ch = Channel.fromList(params.models)

    if (params.download_models) {
        models_ch = DOWNLOAD_MODEL(models_ch)
    }

    if (!params.prepare_dataset) {
        hf_dataset_ch = Channel.fromList(params.datasets).map {
            tuple(
                it.name,
                file(it.path),
                it.containsKey('metadata') && it.metadata ? it.metadata : null
            )
        }
    } else {

        dataset_ch = Channel.fromList(params.datasets)

        build_ch = dataset_ch.filter { it.mode == "build" }
        download_ch = dataset_ch.filter { it.mode == "download" }
        // An HF dataset already on disk, e.g. one chunk of a large dataset
        local_ch = dataset_ch.filter { it.mode == "local" }.map {
            tuple(it.name, file(it.path), it.containsKey('metadata') && it.metadata ? it.metadata : null)
        }

        metadata_ch = build_ch.map {
            tuple(it.name, file(it.metadata), it.containsKey('ground_truth') ? it.ground_truth : null)
        }

        metadata_out = DOWNLOAD_METADATA(metadata_ch)

        built_datasets = BUILD_HF_DATASET(
            metadata_out.metadata,
            params.system_prompt,
            params.user_prompt
        )

        download_input = download_ch.map {
            tuple(it.name, it.url)
        }

        downloaded_datasets = DOWNLOAD_HF_DATASET(download_input)

        downloaded_norm = downloaded_datasets.map { name, dataset_path ->
            tuple(
                name,
                dataset_path,
                params.metadata_map && params.metadata_map.containsKey(name)
                    ? params.metadata_map[name]
                    : null
            )
        }

        hf_dataset_ch = built_datasets.mix(downloaded_norm, local_ch)
    }

    emit:
    models_ch
    hf_dataset_ch
}


workflow FINETUNE {

    take:
    models_ch
    datasets_ch

    main:

    final_input_ch = models_ch
        .combine(datasets_ch.map { name, path, gt -> path })
        .combine(Channel.of(*params.seeds))
        .combine(Channel.of(*params.ranks))
        .combine(Channel.of(*params.learning_rates))

    result = final_input_ch | FINETUNE_MODEL

    emit:
    result
}

workflow FINETUNE_ONLY {
    // Entry point for the finetuning sweep: SETUP resolves the base models and
    // training datasets, FINETUNE crosses them with params.seeds/ranks/learning_rates
    SETUP()

    FINETUNE(SETUP.out.models_ch, SETUP.out.hf_dataset_ch)
}


workflow MAKE_SIGNATURES {
    take:
    sample_metadata_files

    main:
    // Counts come from params.counts_dir. Each source gets its own signature.
    def sources = [geo_counts:    ["_raw_counts_*.tsv*",  "counts"],
                   archs4_rnaseq: ["_archs4_counts.tsv*", "counts"],
                   geo_array:     ["_array.tsv*",         "logexpr"]]
    if (params.sig_sources) {
        def wanted = params.sig_sources.tokenize(',')*.trim()
        def unknown = wanted - sources.keySet()
        if (unknown) error "Unknown sig_sources ${unknown}; choose from ${sources.keySet()}"
        sources = sources.subMap(wanted)
    }
    sig_ch = sample_metadata_files
        .flatMap { metaFile ->
            metaFile.splitCsv(header: true, sep: '\t').collectMany { row ->
                sources.collect { source, spec ->
                    def (pattern, data_type) = spec
                    tuple(row.sig_id, source, data_type, metaFile, files("${params.counts_dir}/${row.accession}${pattern}"))
                }
            }
        }
        .filter { sig_id, source, data_type, metaFile, counts ->
            if (!counts) log.warn "No ${source} counts in ${params.counts_dir} for ${sig_id} - skipping"
            counts as boolean
        }
        .map { sig_id, source, data_type, metaFile, counts -> tuple(sig_id, source, data_type, metaFile, counts[0]) }

    CALCULATE_SIGNATURE(sig_ch)

    emit:
    results = CALCULATE_SIGNATURE.out.results
}

workflow {
    if (params.mode == "benchmark") {
        MAIN(true)
    } else if (params.mode == "predict") {
        MAIN(false)
    } else {
        error "Unknown mode '${params.mode}'. Must be 'benchmark' or 'predict'."
    }
}

workflow MAIN {
    take:
    benchmark  // true = score against ground truth, false = predict only

    main:
    SETUP()
    models_ch   = SETUP.out.models_ch
    datasets_ch = SETUP.out.hf_dataset_ch


    // Models matching params.vllm_models run with vLLM, the rest with unsloth
    run_input = models_ch
        .combine(datasets_ch)
        .map { model, name, dataset_path, ground_truth ->
            tuple(model, dataset_path, name, ground_truth)
        }
        .branch {
            vllm: it[0].toString().tokenize('/')[-1] =~ params.vllm_models
            unsloth: true
        }

    predictions = RUN_MODELS(run_input.unsloth).results
        .mix(RUN_MODELS_VLLM(run_input.vllm).results)

    NORMALISE_GENES(
        predictions,
        file(params.norm_model),
        file(params.norm_db),
        file(params.target_refs),
        5
    )

    NORMALISE_CELLLINES(
        NORMALISE_GENES.out.normalised_results,
        file(params.efo_cache)
    )

    // The confirm stage uses the GEO title/summary when text2term's match is ambiguous
    confirm_input = NORMALISE_CELLLINES.out.normalised_results
        .combine(datasets_ch.map { name, path, gt -> tuple(name, path) }, by: 0)

    CONFIRM_CELLLINES(
        confirm_input,
        file(params.norm_model)
    )

    if (benchmark) {
        predictions_grouped = CONFIRM_CELLLINES.out.normalised_results
            .groupTuple(by: 0)
            .map { name, folders, ground_truths ->
                def folder_list = folders.collect { it.toString() }.join(',')
                return tuple(folder_list, ground_truths[0], name)
            }

        EVALUATE_PREDICTIONS(predictions_grouped)
    } else {
        PREPARE_METADATA(CONFIRM_CELLLINES.out.normalised_results)

        if (params.make_signatures) {
            MAKE_SIGNATURES(PREPARE_METADATA.out.metadata_file)
        }




    }
}


workflow EVAL_ONLY {
    // Scores the CONFIRM_CELLLINES output, the same stage the benchmark path
    // feeds to EVALUATE_PREDICTIONS. The earlier normalised_dir folders have no
    // cell_line_efo_id, which the scoring reads for cell-line accuracy.
    //
    // The folders are named confirmed_cellline_normalised_results_<model>_<dataset>,
    // and both halves can contain underscores, so the dataset is recovered by
    // matching the suffix against the names the run declares, not by splitting on '_'
    def declared_names = (params.metadata_map.keySet() as List) +
        ((params.datasets instanceof List) ? params.datasets.collect { it.name } : [])

    existing_results = Channel.fromPath(
            "${params.cellline_normalised_dir}/confirmed_cellline_normalised_results_*",
            type: 'dir'
        )
        .map { folder ->

            def suffix = folder.name - ~/^confirmed_cellline_normalised_results_/

            // Longest match wins, so "test" cannot shadow a "final_test" alongside it
            def dataset_name = declared_names.unique()
                .findAll { suffix == it || suffix.endsWith("_${it}") }
                .max { it.length() }
                ?: suffix.tokenize('_')[-1]

            // metadata_map is how the benchmark path names its ground truth, so
            // honour it here too and fall back to the curated_<dataset> convention
            def mapped = params.metadata_map[dataset_name]
            def ground_truth = mapped
                ? file(mapped)
                : file("$projectDir/data/metadata/curated_${dataset_name}.groundtruth.txt")

            if (!ground_truth.exists()) {
                error "No ground truth for dataset '${dataset_name}' (from ${folder.name}). Set metadata_map.${dataset_name}, or add ${ground_truth}."
            }

            return tuple(dataset_name, folder, ground_truth)
        }

    predictions_grouped = existing_results
        .groupTuple(by: 0)
        .map { name, folders, ground_truths ->
            // The R script takes all folders as a single comma-separated argument
            def folder_list = folders.collect { it.toString() }.join(',')
            return tuple(folder_list, ground_truths[0], name)
        }

    EVALUATE_PREDICTIONS(predictions_grouped)
}


workflow EVAL_CELLLINE {
    // Evaluate the cell-line normalised output, which has the cell_line_efo_* columns
    existing_results = Channel.fromPath("${params.cellline_normalised_dir}/confirmed_cellline_normalised_results_*", type: 'dir')
        .map { folder ->
            def dataset_name = folder.name.tokenize('_')[-1]
            return tuple(dataset_name, folder, params.cellline_groundtruth[dataset_name])
        }
        // Production runs have no curated truth, so skip them
        .filter { name, folder, gt ->
            if (!gt) log.warn "No cellline_groundtruth entry for '${name}' - skipping ${folder.name}"
            gt as boolean
        }

    predictions_grouped = existing_results
        .groupTuple(by: 0)
        .map { name, folders, ground_truths ->
            def folder_list = folders.collect { it.toString() }.join(',')
            return tuple(folder_list, ground_truths[0], name)
        }

    EVALUATE_PREDICTIONS(predictions_grouped)
}


// Atlas from the annotation bundle and the counts in params.counts_dir. Every step is
// deterministic, so the same bundle and counts give the same atlas.
workflow ATLAS {
    if (!params.annotations) error "Set --annotations to the annotation bundle"
    def bundle = file(params.annotations, checkIfExists: true)
    def inputs = file("${bundle}/inputs", checkIfExists: true)
    def git = { String... a -> (["git", "-C", "${projectDir}"] + a.toList()).execute().text.trim() }
    def commit = git("rev-parse", "HEAD")
    def changed = git("status", "--porcelain", "--untracked-files=no")
    if (changed && !params.allow_uncommitted) {
        error "Uncommitted changes in the pipeline checkout; commit them, or use --allow_uncommitted:\n${changed}"
    }
    def run_info = [
        pipeline_commit: commit,
        pipeline_files_changed_since_commit: changed ? changed.readLines().size() : 0,
        nextflow_version: nextflow.version.toString(),
        run_name: workflow.runName,
        run_start: workflow.start.toString(),
    ].collect { k, v -> "${k}\t${v}" }.join("\n")

    // One archive per source and model: <source>__<model>.tar.gz
    confirmed = channel.fromPath("${bundle}/confirmed/*__*.tar.gz", checkIfExists: true)
        .map { f -> def parts = f.name.replace('.tar.gz', '').split('__'); tuple(parts[0], parts[1], f) }
    ATLAS_NAME_RULES(confirmed, file("${inputs}/target_refs"), file("${inputs}/series_text.jsonl.gz"))
    ATLAS_INPUT(ATLAS_NAME_RULES.out.archive.collect(), inputs, file("${bundle}/output_tokens.tsv", checkIfExists: true))

    // Every group gets a signature from each source with counts for its series. A series'
    // batch comes from its GSE number, so it stays in the same batch whatever else changes.
    def data_types = [geo_counts: 'counts', archs4_rnaseq: 'counts', geo_array: 'logexpr']
    // List the counts folder once: a glob per series rereads the whole folder each time
    def count_files = file(params.counts_dir).listFiles().sort { it.name }.groupBy { it.name.tokenize('_')[0] }
    def matcher = { source -> java.util.regex.Pattern.compile(
        '^GSE[0-9]+' + params.atlas_count_patterns[source].replace('.', '\\.').replace('*', '.*') + '$') }
    batches = ATLAS_INPUT.out.input.flatMap { f ->
        def lines = f.readLines()
        def header = lines[0]
        def accession_col = header.split('\t').toList().indexOf('accession')
        def by_accession = lines.drop(1).groupBy { it.split('\t', -1)[accession_col] }
        data_types.collectMany { source, data_type ->
            def pattern = matcher(source)
            def counts = by_accession.keySet().collectEntries { a ->
                [a, (count_files[a] ?: []).findAll { pattern.matcher(it.name).matches() }] }
                .findAll { a, fs -> fs }
            counts.keySet().groupBy { (it.replace('GSE', '') as long) % params.atlas_batches }
                .collect { batch, accs ->
                    accs = accs.sort()
                    def groups = ([header] + accs.collectMany { by_accession[it] }).join('\n')
                    tuple(source, data_type, batch, groups, accs.collect { counts[it][0] })
                }
        }
    }
    ATLAS_SIGNATURES(batches)

    def atlas_of = [geo_counts: 'geo_rnaseq', archs4_rnaseq: 'archs4_rnaseq', geo_array: 'geo_array']
    builds = ATLAS_SIGNATURES.out.archive.groupTuple()
        .map { source, archives -> tuple(atlas_of[source], source, archives) }
    ATLAS_PROVENANCE(file("${bundle}/MANIFEST.tsv", checkIfExists: true), file("${inputs}/MD5SUMS", checkIfExists: true),
                     file("${bundle}/output_tokens.tsv"), ATLAS_INPUT.out.input, run_info)
    ATLAS_BUILD(builds, ATLAS_INPUT.out.input, ATLAS_INPUT.out.series_models, inputs, file(params.counts_dir),
                ATLAS_PROVENANCE.out)
}

workflow RUN_SIG {
    MAKE_SIGNATURES(channel.fromPath(params.sample_metadata_files))
}


workflow PREFETCH_COUNTS {
    // Needs internet. MAKE_SIGNATURES then reads from params.counts_dir.
    accessions_ch = channel.fromPath(params.accessions)
    DOWNLOAD_RNASEQ_COUNTS(accessions_ch, params.counts_dir)

    // ARCHS4 counts come from the local h5, so only once DOWNLOAD_ARCHS4 has run
    def h5 = file("${params.archs4_dir}/${file(params.archs4_url).name}")
    if (h5.exists()) {
        EXTRACT_ARCHS4_COUNTS(
            accessions_ch, h5,
            file("${params.archs4_dir}/${file(params.archs4_entrez_url).name}"),
            file("${params.norm_db}/genes.json"),
            params.counts_dir
        )
    } else {
        log.warn "No ARCHS4 h5 at ${h5} - skipping ARCHS4 counts (run -entry DOWNLOAD_ARCHS4 first)"
    }
}


workflow PREFETCH_ARRAYS {
    // Needs internet. NORMALISE_ARRAYS then works offline.
    DOWNLOAD_ARRAYS(channel.fromPath(params.accessions), file(params.array_chips), params.array_raw_dir)

    // Built once. Delete params.array_probe_map to rebuild.
    if (!file(params.array_probe_map).exists()) {
        DOWNLOAD_PROBE_MAPS(
            file(params.array_chips), params.ensembl_mart_url, params.archs4_entrez_url,
            file("${params.norm_db}/genes.json")
        )
    }
}


workflow NORMALISE_ARRAYS {
    // Normalises series with no JSON yet in params.counts_dir. Delete a JSON to retry it.
    raw_ch = channel.fromPath("${params.array_raw_dir}/GSE*", type: 'dir')
        .filter { file("${it}/platform.tsv").exists() && !file("${params.counts_dir}/${it.name}_array.json").exists() }

    NORMALISE_ARRAY(raw_ch, file(params.array_chips), file(params.array_probe_map), params.counts_dir)
}


workflow COVERAGE {
    // Per accession and source, whether signatures were made and if not why.
    // The dirs go in as strings, so make them absolute.
    COVERAGE_SUMMARY(
        params.accessions ? files(params.accessions) : [],
        params.sample_metadata_files ? files(params.sample_metadata_files) : [],
        file(params.counts_dir).toString(), file(params.array_raw_dir).toString(),
        file("${params.results_dir}/signatures").toString()
    )
}


workflow DOWNLOAD_ARCHS4 {
    // Needs internet and ~62 GB in params.archs4_dir. Run once per ARCHS4 release.
    DOWNLOAD_ARCHS4_DATA(params.archs4_url, params.archs4_entrez_url)
}


workflow BUILD_EFO {
    // Needs internet. Point params.efo_cache at the resulting .cache dir.
    BUILD_EFO_CACHE(params.cellline_ontologies, params.efo_url, params.cellosaurus_obo_url)
}


workflow BUILD_GENE_DB {
    // Rebuilds from NCBI, which takes hours. DOWNLOAD_GENE_DB is usually enough.
    BUILD_GENE_DATABASE(file(params.norm_db).name)
}


workflow DOWNLOAD_GENE_DB {
    // Fetch the prebuilt database into params.norm_db. Needs internet.
    DOWNLOAD_GENE_DATABASE(file(params.norm_db).name, params.gene_db_url)
}


workflow DOWNLOAD_TARGET_REFS {
    // Needs internet. NORMALISE_GENES then reads params.target_refs.
    DOWNLOAD_TARGET_REFERENCES(
        file(params.target_refs).name,
        params.hgnc_url, params.mirbase_url, params.circbase_url,
        file(params.circatlas_zip).exists() ? file(params.circatlas_zip) : []
    )
}


workflow CELLLINE_ONLY {
    // Normalise cell lines over already gene-normalised results, mirroring EVAL_ONLY.
    existing_results = Channel.fromPath("${params.normalised_dir}/normalised_results_*", type: 'dir')
        .map { folder ->
            def dataset_name = folder.name.tokenize('_')[-1]
            def ground_truth = "$projectDir/data/metadata/curated_${dataset_name}updated.txt"
            return tuple(dataset_name, folder, ground_truth)
        }

    NORMALISE_CELLLINES(existing_results, file(params.efo_cache))

    // Attach the "<name>updated" HF dataset for GEO context, or a placeholder if absent
    no_dataset = file("${projectDir}/assets/no_dataset")
    confirm_input = NORMALISE_CELLLINES.out.normalised_results.map { name, folder, gt ->
        def ds = file("${params.datasets_dir}/${name}updated")
        tuple(name, folder, gt, ds.exists() ? ds : no_dataset)
    }

    CONFIRM_CELLLINES(confirm_input, file(params.norm_model))
}
