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

// Consensus metadata
// Curated groupings appended to the model predictions, so that manually
// annotated series are turned into signatures alongside the predicted ones
params.consensus_curated = []
// RNA-seq GEO accessions, one per line under a gse header, only the RNA-seq
// series of the curated files have counts to compute a signature from
params.series_inventory = "$projectDir/data/metadata/rnaseq_series.txt"
// Annotation of the build the GEO counts are aligned to, fetched by
// DOWNLOAD_ANNOTATION, the source of entrez_gene_id
params.gene_annotation = "$projectDir/data/metadata/Human.GRCh38.p13.annot.tsv"
params.gene_annotation_url = "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz"
// Shortens the model names taken from the prediction filenames, pattern=label
params.model_labels = ""

// finetuning
params.seeds = [42, 12345]
params.learning_rates = [2e-4]
params.ranks = [16]

// Flags
params.download_models = false
params.prepare_dataset = true
params.keepsummary = false


include { DOWNLOAD_MODEL } from './modules/download_models'
include { DOWNLOAD_METADATA } from './modules/download_metadata'
include { BUILD_HF_DATASET } from './modules/build_hf_dataset'
include { RUN_MODELS } from './modules/run_models'
include { NORMALISE_GENES } from './modules/normalise_genes'
include { NORMALISE_CELLLINES } from './modules/normalise_celllines'
include { CONFIRM_CELLLINES } from './modules/confirm_celllines'
include { BUILD_GENE_DATABASE } from './modules/build_gene_db'
include { DOWNLOAD_GENE_DATABASE } from './modules/download_gene_db'
include { BUILD_EFO_CACHE } from './modules/build_efo_cache'
include { FINETUNE_MODEL } from './modules/finetune_model'
include { DOWNLOAD_RNASEQ_COUNTS } from './modules/download_rnaseq_counts'
include { DOWNLOAD_HF_DATASET } from './modules/download_hf_dataset'
include { EVALUATE_PREDICTIONS } from './modules/evaluate_predictions'
include { CALCULATE_SIGNATURE } from './modules/calculate_signature'
include { PREPARE_CONSENSUS } from './modules/prepare_consensus'
include { DOWNLOAD_GENE_ANNOTATION } from './modules/download_annotation'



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

        hf_dataset_ch = built_datasets.mix(downloaded_norm)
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
    counts_dir
    sample_metadata_files

    main:
    DOWNLOAD_RNASEQ_COUNTS(sample_metadata_files, counts_dir)

    // Every signature reads from the shared counts directory, so hold them all
    // back until the last download has landed.
    done_signal = DOWNLOAD_RNASEQ_COUNTS.out.count_files
        .collect()
        .map { "DONE" }

    sig_ch = sample_metadata_files
        .combine(done_signal)
        .combine(counts_dir)
        .flatMap { metaFile, signal, dir ->
            def rows = metaFile.splitCsv(header: true, sep: '\t')
            return rows.collect { row ->
                tuple(row.sig_id, metaFile, dir)
            }
        }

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


    predictions = models_ch
        .combine(datasets_ch)
        .map { model, name, dataset_path, ground_truth ->
            tuple(model, dataset_path, name, ground_truth)
        }
    | RUN_MODELS

    NORMALISE_GENES(
        predictions.results,
        file(params.norm_model),
        file(params.norm_db),
        5
    )

    NORMALISE_CELLLINES(
        NORMALISE_GENES.out.normalised_results,
        file(params.efo_cache)
    )

    // Re-attach the HF dataset by name so the confirm stage can use the GEO
    // title/summary as context when text2term's match is ambiguous.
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
        // Collect every model that ran a dataset, so that experiments the
        // models agree on become one signature rather than one per model
        consensus_input = CONFIRM_CELLLINES.out.normalised_results
            .map { name, folder, gt -> tuple(name, folder) }
            .groupTuple(by: 0)

        // The inventory is only read alongside the curated files, so a run
        // without them stages a placeholder rather than requiring the file
        inventory = params.consensus_curated
            ? file(params.series_inventory)
            : file("$projectDir/assets/NO_FILE")

        PREPARE_CONSENSUS(
            consensus_input,
            Channel.fromList(params.consensus_curated).map { file(it) }.collect().ifEmpty([]),
            inventory,
            file(params.gene_annotation)
        )

        MAKE_SIGNATURES(
            Channel.value(file(params.counts_dir)),
            PREPARE_CONSENSUS.out.metadata_file
        )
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


workflow RUN_SIG {
    counts_dir_ch = channel.fromPath(params.counts_dir, type: 'dir')
    metadata_ch   = channel.fromPath(params.sample_metadata_files)

    MAKE_SIGNATURES(counts_dir_ch, metadata_ch)
}


workflow BUILD_EFO {
    // Needs internet, so run once up front. Point params.efo_cache at the
    // resulting .cache dir and every later run works offline.
    BUILD_EFO_CACHE(params.cellline_ontologies, params.efo_url, params.cellosaurus_obo_url)
}


workflow BUILD_GENE_DB {
    // Rebuilds from NCBI, which takes hours. Prefer DOWNLOAD_GENE_DB unless a
    // fresher snapshot than params.gene_db_url is needed. Needs internet, so run
    // once up front. NORMALISE_GENES then reads the database from params.norm_db
    // on every later run.
    BUILD_GENE_DATABASE(file(params.norm_db).name)
}


workflow DOWNLOAD_ANNOTATION {
    // Fetches the GEO annotation of the build the counts are aligned to, which
    // PREPARE_CONSENSUS reads for Entrez ids. Needs internet, so run once up
    // front, and keep it in step with the counts the signatures are built from.
    DOWNLOAD_GENE_ANNOTATION(
        file(params.gene_annotation).name,
        params.gene_annotation_url
    )
}


workflow DOWNLOAD_GENE_DB {
    // The usual way to populate params.norm_db: fetch the prebuilt database
    // instead of rebuilding it from NCBI. Needs internet, so run once up front.
    DOWNLOAD_GENE_DATABASE(file(params.norm_db).name, params.gene_db_url)
}
