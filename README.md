# LLM-GeoSig

A Nextflow pipeline for automated annotation of bulk RNA-seq experiments from GEO using large language models (LLMs), followed by differential gene expression signature generation. Starting from GEO series metadata, LLM-GeoSig classifies samples into case/control groups, identifies the perturbed gene and perturbation type, normalises predicted gene symbols and cell lines against reference ontologies, and computes gene expression signatures ready for downstream analysis.

The fine-tuned annotation models and the curated datasets used in this work are published on the HuggingFace Hub - see [Data and container availability](#data-and-container-availability).

---

## Quick start - annotate your GSEs of interest

The most common use of the pipeline: download a fine-tuned annotation model, build a dataset from a list of GEO series, and run the model end-to-end (with `Magistral-Small-2509` performing gene/cell-line normalisation) to produce gene expression signatures.

**1. Clone and authenticate.** The models and datasets are private, so register your HuggingFace token as a Nextflow secret (used by the download steps):

```bash
git clone https://github.com/soulj/LLM-GeoSig.git
cd LLM-GeoSig
nextflow secrets set HF_TOKEN hf_xxxxxxxxxxxxxxxxxxxxxxxx
```

**2. Get the normalisation model.** `Magistral-Small-2509` normalises predicted gene symbols and confirms cell lines. Download it from HuggingFace [`mistralai/Magistral-Small-2509`](https://huggingface.co/mistralai/Magistral-Small-2509) repo (no gated access needed). The pipeline expects it locally under `data/models/`:

```bash
hf download mistralai/Magistral-Small-2509 --local-dir data/models/Magistral-Small-2509
```

**3. List your GEO series.** A plain text/TSV file with an `accession` header, one GSE per line:

```
accession
GSE125984
GSE143789
GSE150223
```

**4. Write a params file** (`predict.yaml`):

```yaml
mode: "predict"
download_models: true                                # pull the model from the Hub
models:
  - "jsoul/geo-perturbation-grouping-qwen3-4b"       # or ...-qwen3-30b-a3b for the larger model
datasets:
  - name: "my_gses"
    mode: "build"                                    # download GEO metadata + build the dataset
    metadata: "data/metadata/my_gses.txt"            # the accession file from step 3
norm_model: "data/models/Magistral-Small-2509"
counts_dir: "data/counts"
```

**5. Build the cell-line ontology cache (once).** Cell-line normalisation maps mentions to EFO/Cellosaurus (CVCL) terms using a local ontology cache. Build it once (needs internet). It populates `.cache/` (pointed to by `efo_cache`) and is reused by every subsequent run:

```bash
nextflow run . -entry BUILD_EFO
```

**6. Get the gene database (once).** Gene-symbol normalisation resolves predicted symbols and aliases against a reference gene database derived from NCBI Gene. Download the prebuilt copy (needs internet). It populates `data/gene_database/` (pointed to by `norm_db`) and is reused by every subsequent run:

**6. Get the gene database (once).** Gene-symbol normalisation resolves predicted symbols and aliases against a reference gene database derived from NCBI Gene. Download the prebuilt copy (needs internet). It populates `data/gene_database/` (pointed to by `norm_db`) and is reused by every subsequent run:

```bash
nextflow run . -entry DOWNLOAD_GENE_DB
```

Rebuilding it from NCBI instead takes several hours, see [Getting the gene database](#getting-the-gene-database).

Then fetch the HGNC, miRBase and circBase files the circRNA, miRNA and ID rules use, into `data/target_refs/`:

```bash
nextflow run . -entry DOWNLOAD_TARGET_REFS
```

**Download the RNA-seq counts (once per accession list).** Needs internet. Fetches NCBI's GEO count matrices into `counts_dir`. Accessions already there are skipped:

```bash
nextflow run . -entry PREFETCH_COUNTS --accessions data/metadata/my_gses.txt
```

To also make signatures from [ARCHS4](https://archs4.org) RNA-seq counts, download the ARCHS4 human gene file once (~62 GB, needs internet) into `archs4_dir` before running `PREFETCH_COUNTS`. `PREFETCH_COUNTS` then also writes `<GSE>_archs4_counts.tsv.gz` for each series in ARCHS4, with Ensembl genes mapped to Entrez using Ensembl's own links from the same release (107). Where Ensembl links a gene to several Entrez IDs, the one whose symbol matches is kept, using the gene database from step 6. Ensembl genes that share an Entrez ID are summed. The counts files carry only Entrez IDs, so `counts_dir/archs4_ensembl_entrez.tsv` records every ARCHS4 gene with its Ensembl links, the Entrez ID it went to and a `status` (`kept`, `summed`, `no_entrez_link` or `no_unique_symbol_match`). ARCHS4 only serves its newest release, so the release you got is recorded in `archs4_dir/archs4_version.txt`. Samples ARCHS4 rates as likely single-cell are kept but listed as warnings in the task's `.command.err`:

```bash
nextflow run . -entry DOWNLOAD_ARCHS4
```

**Download and normalise microarray series (once per accession list).** Human Affymetrix, one-colour Agilent and Illumina series are processed from the raw files in GEO. `PREFETCH_ARRAYS` needs internet. It downloads each sample's CEL or Agilent Feature Extraction file, or for Illumina the series' non-normalised file (older series without one: each sample's BeadStudio file, plus the GPL's probe IDs by array address), and the series matrix into `array_raw_dir/<GSE>/`. One-colour series with none of these raw files get the series matrix alone. The first time, it also builds the probe-to-gene map (`array_probe_map`) from Ensembl 107's array maps, falling back to the maker's Entrez ID (or failing that, gene symbol) in the GEO platform table for probes Ensembl leaves out. This downloads ~1.6 GB of platform tables, so it only runs when the map is missing. Delete the map to rebuild it, e.g. after adding chips to `assets/array_chips.tsv`. `NORMALISE_ARRAYS` then works offline and writes `<GSE>_array.tsv.gz` (log2, Entrez genes × GSMs) to `counts_dir`, with `<GSE>_array_probes.tsv.gz` (what happened to each probe) and `<GSE>_array.json` (chip, method, package versions, how Illumina columns were matched, and for series matrices why the raw files weren't used and the submitter's processing notes):

```bash
nextflow run . -entry PREFETCH_ARRAYS  --accessions data/metadata/my_gses.txt
nextflow run . -entry NORMALISE_ARRAYS
```

| Maker | Method |
|---|---|
| Affymetrix | RMA (`oligo`, or `affy` for 3′ arrays such as U133 and PrimeView), following NASA GeneLab GL-DPPD-7114. HuEx at probe set level, Clariom S/D and HTA 2.0 mapped through their Bioconductor `.db` packages |
| Agilent one-colour | `limma` normexp background correction and quantile normalisation, following GeneLab GL-DPPD-7112. Custom designs built from catalogue probes are mapped through the union of Ensembl's Agilent maps |
| Illumina | `limma::neqc` with the detection p-values, or log2 + quantile without them. File columns are matched to GSMs by label and checked against the series matrix by correlation, and the series matrix is used instead if the two disagree. Per-sample BeadStudio files are named by GSM, and their old TargetIDs are translated to the GPL's probe IDs through the array address |
| Series matrix (fallback) | Where the raw files are missing or can't be used (no method for the chip, IDAT only, unreadable files, columns not matched), the submitter's processed values from the series matrix: linear values are logged, then quantile normalised. Probes are mapped with the map of the chip whose IDs are the GPL's. Platforms used only this way are `series_matrix` rows in `assets/array_chips.tsv`. Centred or ratio values and tables under 5,000 probes are skipped |

Probes that map to several genes are dropped, and the highest-mean probe is kept for each gene. Two-colour series, and series whose raw files and series matrix can't be used, are skipped, and the reason is saved in `array_raw_dir/<GSE>/skipped.tsv` or `<GSE>_array.json`. Skipped series aren't tried again. Delete those files to retry. `-entry COVERAGE` then lists, per series and source, whether signatures were made and, if not, why.

**7. Run:**

```bash
nextflow run . -params-file predict.yaml
```

This downloads GEO metadata for each accession, annotates case/control perturbation groups with the fine-tuned model, normalises gene symbols and cell lines, then computes gene signatures from the prefetched counts under `results/` and `data/signatures/`.

---

## Pipeline summary

LLM-GeoSig has two modes:

1. Candidate models are finetuned and then **benchmarked on held-out validation and test datasets** with curated ground-truth annotations.
2. The models selected from benchmarking are run **end-to-end on new GEO datasets** to produce gene expression signatures.


The default entry point routes on `mode` (`benchmark` or `predict`). Both modes share the annotation and normalisation stages and differ only in the final step.

```
GEO series metadata
      │
      ▼
Download metadata (DOWNLOAD_METADATA)
      │
      ▼
Build HuggingFace dataset (BUILD_HF_DATASET)
  or  Download existing HF dataset (DOWNLOAD_HF_DATASET)
      │
      ▼
LLM annotation of experimental groups (RUN_MODELS)
      │
      ▼
Normalise predicted gene symbols (NORMALISE_GENES)
      │
      ▼
Normalise cell lines to EFO/Cellosaurus (NORMALISE_CELLLINES → CONFIRM_CELLLINES)
      │
      ├── [benchmark] Score against ground truth (EVALUATE_PREDICTIONS)
      │
      └── [predict]  Prepare sample metadata (PREPARE_METADATA)
                           │
                           ▼
                  Download RNA-seq counts (DOWNLOAD_RNASEQ_COUNTS)
                           │
                           ▼
                  Calculate gene signatures (CALCULATE_SIGNATURE)
```

---

## Requirements

- [Nextflow](https://www.nextflow.io/) - tested on v25.10.4
- [Singularity](https://sylabs.io/singularity/) / Apptainer (containers are pulled from GHCR, see [Containers](#containers))
- A GPU for the model inference and finetuning steps (`RUN_MODELS`, `FINETUNE_MODEL`, `NORMALISE_GENES`, `CONFIRM_CELLLINES`)
- A [HuggingFace](https://huggingface.co/) account with a token, since the fine-tuned models and datasets are private (request access), plus the [`hf` CLI](https://huggingface.co/docs/huggingface_hub/guides/cli) for the manual `Magistral` download

---

## Installation

```bash
git clone https://github.com/soulj/LLM-GeoSig.git
cd LLM-GeoSig

# Register your HuggingFace token so the download steps can reach the private repos
nextflow secrets set HF_TOKEN hf_xxxxxxxxxxxxxxxxxxxxxxxx

# Fetch the (public) normalisation model
hf download mistralai/Magistral-Small-2509 --local-dir data/models/Magistral-Small-2509
```

See [Data and container availability](#data-and-container-availability) for the models and datasets, and [Quick start](#quick-start--annotate-your-gses-of-interest) for a worked run.

---

## Usage

The pipeline is driven by a params file which controls which models, datasets and options are ran:

```bash
nextflow run . -params-file benchmark.yaml
```

A params file must at minimum set `mode`, `models` and `datasets`. Three runnable examples ship with the pipeline:

| File | Run with |
|---|---|
| [`benchmark.yaml`](benchmark.yaml) | `nextflow run . -params-file benchmark.yaml` |
| [`predict.yaml`](predict.yaml) | `nextflow run . -params-file predict.yaml` |
| [`finetune.yaml`](finetune.yaml) | `nextflow run . -entry FINETUNE_ONLY -params-file finetune.yaml` |

### Benchmark mode

Evaluates model annotation performance (case/control grouping, perturbed gene, perturbation type) against curated ground truth. The example below reproduces the benchmark against the published held-out test set by pulling both the model and the dataset from the Hub:

```yaml
# benchmark.yaml
mode: "benchmark"
download_models: true
models:
  - "jsoul/geo-perturbation-grouping-qwen3-4b"
  - "jsoul/geo-perturbation-grouping-qwen3-30b-a3b"
datasets:
  - name: "test"
    mode: "download"                                  # fetch the published dataset from the Hub
    url: "jsoul/geo-perturbation-grouping-test"       # HF repo ID
metadata_map:
  test: "data/metadata/curated_test_clean.groundtruth.txt"  # local ground truth for scoring
```

You can also build benchmark datasets locally from an accession list + ground-truth file with `mode: "build"` (see [Dataset configuration](#dataset-configuration)).

```bash
nextflow run . -params-file benchmark.yaml
```

### Predict mode

Annotates new GEO datasets with a fine-tuned model, then normalises, downloads counts and computes signatures. See [Quick start](#quick-start--annotate-your-gses-of-interest) for the full worked example.

```yaml
# predict.yaml
mode: "predict"
download_models: true
models:
  - "jsoul/geo-perturbation-grouping-qwen3-4b"
datasets:
  - name: "new_study"
    mode: "build"
    metadata: "data/metadata/new_study_accessions.txt"
norm_model: "data/models/Magistral-Small-2509"
counts_dir: "data/counts"
```

```bash
nextflow run . -params-file predict.yaml
```

To run inference at scale over the published 6,490-study production sweep instead of your own accession list, swap the dataset entry for a `download`-mode one:

```yaml
datasets:
  - name: "production"
    mode: "download"
    url: "jsoul/geo-perturbation-grouping-production"
```

---

## Parameters

### Core

| Parameter | Default | Description |
|---|---|---|
| `mode` | *(required)* | `benchmark` or `predict` |
| `models` | *(required)* | List of model paths/IDs to run |
| `datasets` | *(required)* | List of dataset definitions (see [Dataset configuration](#dataset-configuration)) |
| `download_models` | `false` | Download the `models` from the HuggingFace Hub before running |
| `prepare_dataset` | `true` | Build/download datasets, set `false` to use local datasets directly |
| `keepsummary` | `false` | Use the GEO metadata summary section |

### Paths and cache

| Parameter | Default | Description |
|---|---|---|
| `models_dir` | `data/models` | LLM model weights |
| `metadata_dir` | `data/metadata` | Downloaded GEO metadata |
| `datasets_dir` | `data/datasets` | Built datasets |
| `results_dir` | `results` | Top-level results directory |
| `normalised_dir` | `results/normalised` | Normalised prediction outputs |
| `finetuned_models_dir` | `data/models/finetuned` | Finetuned model outputs |
| `counts_dir` | `data/counts` | RNA-seq count matrices, filled by `PREFETCH_COUNTS` |
| `archs4_dir` | `data/archs4` | ARCHS4 human gene h5 and Ensembl's Entrez links, filled by `DOWNLOAD_ARCHS4` |
| `archs4_url` | ARCHS4 `human_gene_v2.latest.h5` | ARCHS4 file to download (only the newest release is served) |
| `archs4_entrez_url` | Ensembl 107 `entrez.tsv.gz` | Ensembl's Entrez links for the Ensembl release ARCHS4 is built on |
| `array_raw_dir` | `data/arrays` | Raw array files from GEO, filled by `PREFETCH_ARRAYS`. Can get large |
| `array_chips` | `assets/array_chips.tsv` | Supported chips: reader, RMA target, Ensembl array map, Bioconductor `.db` package, GEO platform |
| `array_probe_map` | `archs4_dir/ensembl107_array_probes.tsv.gz` | Probe → Ensembl → Entrez map, built by `PREFETCH_ARRAYS` when missing |
| `ensembl_mart_url` | Ensembl 107 BioMart dumps | Source of the array probe maps |
| `cache_dir` | `.cache` | Root cache directory |
| `hf_cache` | `.cache/huggingface` | HuggingFace model/dataset cache |
| `triton_cache` | `.cache/triton` | Triton kernel cache |

### Prompts

| Parameter | Default | Description |
|---|---|---|
| `system_prompt` | `data/prompts/system_prompt.txt` | System prompt for LLM annotation |
| `user_prompt` | `data/prompts/user_prompt.txt` | User prompt for LLM annotation |
| `metadata_map` | `[:]` | Map of downloaded dataset names → local metadata paths |

### Gene normalisation

| Parameter | Default | Description |
|---|---|---|
| `norm_model` | `data/models/Magistral-Small-2509` | LLM used for gene symbol (and cell-line confirmation) normalisation |
| `norm_db` | `data/gene_database` | Reference gene database |
| `gene_db_url` | Dropbox zip | Prebuilt gene database fetched by `DOWNLOAD_GENE_DB` |
| `target_refs` | `data/target_refs` | HGNC, miRBase and circBase files fetched by `DOWNLOAD_TARGET_REFS` |
| `hgnc_url`, `mirbase_url`, `circbase_url` | current releases | Where `DOWNLOAD_TARGET_REFS` fetches them from |
| `circatlas_zip` | `human_bed_v3.0.zip` | circAtlas 3.0 human table, downloaded by hand. Optional |

### Cell-line normalisation

Cell-line mentions are mapped to EFO / Cellosaurus (CVCL) terms with [text2term](https://github.com/ccb-hms/ontology-mapper), with LLM confirmation for ambiguous matches.

| Parameter | Default | Description |
|---|---|---|
| `efo_url` | `http://www.ebi.ac.uk/efo/efo.owl` | EFO ontology source |
| `cellosaurus_obo_url` | `https://ftp.expasy.org/databases/cellosaurus/cellosaurus.obo` | Cellosaurus source |
| `cellline_ontologies` | `EFO,CVCL` | Ontology acronyms to match against |
| `efo_cache` | `.cache` | Cache directory produced by `BUILD_EFO` (see below) |
| `cellline_min_score` | `0.8` | text2term score to auto-accept without the LLM |
| `cellline_candidate_floor` | `0.3` | Minimum score for a candidate offered to the LLM stage |
| `cellline_candidate_topk` | `5` | Candidates kept for the LLM stage |
| `cellline_mapper` | `tfidf` | text2term mapper |
| `cellline_confirm` | `true` | Run the local-LLM confirmation stage on pending terms |
| `cellline_checkpoint_dir` | `results/cellline_checkpoints` | Incremental output + restart state (see [Resuming a terminated run](#resuming-a-terminated-run)) |

### Finetuning

| Parameter | Default | Description |
|---|---|---|
| `seeds` | `[42, 12345]` | Random seeds to sweep |
| `learning_rates` | `[2e-4]` | Learning rates to sweep |
| `ranks` | `[16]` | LoRA ranks to sweep |

---

## Dataset configuration

Datasets are a list of maps. Each entry has a `mode` field:

**`build`** downloads metadata from GEO and constructs a HuggingFace dataset.

```yaml
datasets:
  - name: "my_dataset"
    mode: "build"
    metadata: "data/metadata/accessions.txt"
    ground_truth: "data/metadata/curated_my_dataset.txt"  # optional, required for benchmark
```

**`download`** downloads a pre-built dataset from the HuggingFace Hub. `url` is the **HuggingFace repo ID** (passed straight to `hf download --repo-type dataset`), not a full URL:

```yaml
datasets:
  - name: "test"
    mode: "download"
    url: "jsoul/geo-perturbation-grouping-test"
```

The published datasets for this project are:

| Repo ID | Contents |
|---|---|
| [`jsoul/geo-perturbation-grouping-train`](https://huggingface.co/datasets/jsoul/geo-perturbation-grouping-train) | SFT `train` (2,400) + `validation` (600) splits |
| [`jsoul/geo-perturbation-grouping-test`](https://huggingface.co/datasets/jsoul/geo-perturbation-grouping-test) | Held-out `test` set (300), disjoint from train/validation |
| [`jsoul/geo-perturbation-grouping-production`](https://huggingface.co/datasets/jsoul/geo-perturbation-grouping-production) | 6,490-study inference-only sweep of GEO (no labels) |

For downloaded datasets, `metadata_map` associates the dataset with a local metadata (ground-truth) file used for benchmark scoring:

```yaml
metadata_map:
  test: "data/metadata/curated_test_clean.groundtruth.txt"
```

### Curated files shipped with the repo

The Hub datasets carry the prompts. The labels live here, under `data/metadata/`:

A series can contribute more than one curated comparison, so rows exceed series.

| File | Series | Rows | Use |
|---|---|---|---|
| `curated_training_updated.groundtruth.txt` | 3,000 | 3,737 | Curated groupings for the train + validation series |
| `curated_test_clean.groundtruth.txt` | 300 | 397 | Curated groupings for the held-out test series |
| `curated_postsep2025.groundtruth.txt` | 461 | 551 | Curated groupings for series released after the benchmarked models |
| `tiny-test.txt` | 7 | 7 | Accessions used by [`tiny-test.yaml`](tiny-test.yaml) as a quick smoke test |

The `cell_line_gt_*` columns are read only by the benchmark scoring.

---

## Workflows

The default `nextflow run .` runs the `MAIN` workflow, routed by `mode`. The pipeline also has several named workflows that can be run standalone with `-entry`.

| Workflow | Entry | Description |
|---|---|---|
| *(default)* → `MAIN` | `nextflow run . -params-file …` | Full pipeline, routes to benchmark or predict on `mode` |
| `SETUP` | `-entry SETUP` | Download models and build/download datasets only |
| `FINETUNE_ONLY` | `-entry FINETUNE_ONLY` | Finetune models across seeds, ranks and learning rates (see [`finetune.yaml`](finetune.yaml)) |
| `MAKE_SIGNATURES` | *(via `RUN_SIG`)* | Compute signatures from the counts and array matrices in `counts_dir`, one set per source under `signatures/geo_counts/`, `signatures/archs4_rnaseq/` and `signatures/geo_array/` |
| `RUN_SIG` | `-entry RUN_SIG` | Standalone signature generation from existing metadata + counts |
| `PREFETCH_COUNTS` | `-entry PREFETCH_COUNTS` | Download NCBI GEO count matrices for `accessions` into `counts_dir` (needs internet), plus ARCHS4 counts if `DOWNLOAD_ARCHS4` has run |
| `COVERAGE` | `-entry COVERAGE` | Per accession and source (`accessions` and/or `sample_metadata_files`), whether signatures were made and, if not, why. Writes `coverage.tsv`, `coverage_signatures.tsv` and `coverage_summary.tsv` to `results_dir/coverage/` |
| `DOWNLOAD_ARCHS4` | `-entry DOWNLOAD_ARCHS4` | Download the ARCHS4 human gene h5 into `archs4_dir` (needs internet, ~62 GB) |
| `PREFETCH_ARRAYS` | `-entry PREFETCH_ARRAYS` | Download raw array files for `accessions` into `array_raw_dir`, and build the probe map if missing (needs internet) |
| `NORMALISE_ARRAYS` | `-entry NORMALISE_ARRAYS` | Normalise each downloaded array series not yet in `counts_dir` to log2 Entrez × GSM (offline) |
| `EVAL_ONLY` | `-entry EVAL_ONLY` | Re-score existing cell-line-confirmed predictions against ground truth |
| `CELLLINE_ONLY` | `-entry CELLLINE_ONLY` | Re-run cell-line normalisation over existing gene-normalised results |
| `BUILD_EFO` | `-entry BUILD_EFO` | Build the EFO + Cellosaurus cache for offline cell-line normalisation |
| `DOWNLOAD_GENE_DB` | `-entry DOWNLOAD_GENE_DB` | Download the prebuilt reference gene database for gene-symbol normalisation |
| `BUILD_GENE_DB` | `-entry BUILD_GENE_DB` | Rebuild that gene database from NCBI (slow, only for a fresher snapshot) |
| `DOWNLOAD_TARGET_REFS` | `-entry DOWNLOAD_TARGET_REFS` | Download the HGNC, miRBase and circBase files for the gene-name rules |
| `ATLAS` | `-entry ATLAS --annotations <bundle>` | Build the perturbMatch atlas from the deposited annotation bundle and the counts in `counts_dir`, see [`atlas/README.md`](atlas/README.md) |

### Building the cell-line ontology cache

Cell-line normalisation needs a local ontology cache. Build it once (needs internet), then point `efo_cache` at the resulting `.cache` directory for offline runs:

```bash
nextflow run . -entry BUILD_EFO
```

### Getting the gene database

Gene-symbol normalisation needs a reference gene database derived from NCBI Gene. Get it once (needs internet). It is written to `data/gene_database` (pointed to by `norm_db`) and reused on every subsequent run.

Download the prebuilt database (~70 MB zip, ~125 MB unpacked). This is the recommended route:

```bash
nextflow run . -entry DOWNLOAD_GENE_DB
```

Point `gene_db_url` elsewhere to fetch a different snapshot. The archive must be a zip containing a single directory of `genes.json`, `genes.pkl`, `symbol_lookup.pkl` and `gene_index.faiss`.

Alternatively, rebuild it from NCBI Gene. This walks the whole human gene set through E-utilities and takes several hours, so only do it when you need a fresher snapshot than the prebuilt one:

```bash
nextflow run . -entry BUILD_GENE_DB
```

### How gene names are normalised

`scripts/normalise_genes.py` tries these in order, using `scripts/gene_lookup.py`:

1. **circRNA.** Any name starting `circ` or `hsa_circ`, in any case, is kept as a circRNA and never mapped to a gene. A 7-digit circBase number gives `target_id = circBase:hsa_circ_XXXXXXX` and the host gene from circBase. A circAtlas ID, or a host gene plus isoform number that names a circAtlas entry, gives a `circAtlas:` ID. A host gene alone (`circ-SHPRH`) goes in `host_gene` with no ID, since one gene can make many circRNAs.
2. **miRNA.** Mature or precursor names (`miR-340-5p`, `hsa-miR-520b`, `miRNA-146a`, `let-7a`, `MIR16`) go through miRBase to the precursor and its HGNC `MIR` symbol. When several loci make the same mature miRNA the first is taken and the method is `mirna_multilocus`.
3. **Exact NCBI symbol**, ignoring case.
4. **Database IDs.** `LOC<digits>` gives `NCBIGene:<digits>`, `CATG…` gives `FANTOM_CAT:`, `ENSG…`/`ENST…` gives `Ensembl:`.
5. **Fuzzy search and model.** Up to `top_k` distinct genes whose NCBI aliases best match the name are passed to the model. Names with no candidates are kept with method `unmatched`.

Each output row also gets `pert_name_original`, `target_id` (HGNC ID where there is one), `entrez_id`, `biotype` (from the HGNC locus type) and `host_gene`, following the same rules as the curated truth.

### Resuming a terminated run

`CELLLINE_ONLY` runs one task per results directory, and the LLM confirmation stage
queries the model once per distinct cell-line term. Over a large number of files that
is a long-lived task, and Nextflow only publishes a task's output once it finishes. Both
stages therefore also write into `cellline_checkpoint_dir`, which lives outside the
Nextflow work directory:

- **Output as it goes.** Each finished TSV appears under
  `results/cellline_checkpoints/<stage>_<dataset>/` as soon as it is written, so results
  are readable while the run is still going, and survive a kill.
- **Restart where it left off.** Every LLM decision is appended to `_llm_decisions.jsonl`
  and fsynced before the next term starts, and stage 1 caches its term mappings in
  `_stage1_terms.json`. Re-running the same command replays those instead of re-querying
  the model, and copies back TSVs that are already done. If nothing is left to confirm,
  the model is never loaded at all.

So after a termination, just run the same command again:

```bash
nextflow run . -entry CELLLINE_ONLY --normalised_dir results/normalised
```

Adding `-resume` is still worthwhile, as it lets Nextflow skip tasks that fully completed,
but it is not required, because the checkpoint makes the stages idempotent even when the
work directory is gone. Writes are tmp-then-rename, so a process killed mid-write never
leaves a half-file that a later run mistakes for finished work. TSVs added to the input
between runs are picked up, and only their new terms are mapped.

To force a clean re-run, delete the relevant directory under
`results/cellline_checkpoints/`.

### Re-running evaluation on existing results

```bash
nextflow run . -entry EVAL_ONLY -params-file benchmark.yaml --cellline_normalised_dir results/cellline_normalised
```

This scores the `confirmed_cellline_normalised_results_*` folders, the `CONFIRM_CELLLINES` output that the benchmark path also feeds to `EVALUATE_PREDICTIONS`. The earlier `results/normalised` folders are not scored: they predate cell-line normalisation and carry no `cell_line_efo_id`, so cell-line accuracy would come back empty for every row rather than wrong.

The folders are named `confirmed_cellline_normalised_results_<model>_<dataset>`. Since either half can contain underscores, the dataset is recovered by matching the folder suffix against the names the run declares in `datasets` and `metadata_map`, so pass the same params file the predictions were produced with.

Ground truth comes from `metadata_map[<dataset>]` when set, otherwise from the `data/metadata/curated_<dataset>.groundtruth.txt` convention. If neither resolves the run stops with the dataset name and the path it looked for. The training set is one of the names that needs the map, because its file is `curated_training_updated.groundtruth.txt` rather than `curated_train.groundtruth.txt`:

```yaml
metadata_map:
  train: "data/metadata/curated_training_updated.groundtruth.txt"
```

Run without a params file, the dataset falls back to the last `_`-separated token of the folder name, which is only correct for dataset names that contain no underscore.

---

## Output structure

```
results/
├── normalised/
│   └── normalised_results_<dataset_name>/   # per-model, per-dataset TSVs (genes + cell lines)
├── signatures/                              # computed gene expression signatures
└── evaluation/
    └── evaluation_<dataset_name>/           # precision/recall metrics vs ground truth

data/
├── arrays/                                  # raw array files from GEO, one folder per GSE
├── counts/                                  # RNA-seq counts and normalised array matrices
└── signatures/                              # computed gene expression signatures
```

---

## Data and container availability

All project models and datasets are hosted on the **HuggingFace Hub**

- **Fine-tuned annotation models**. Pull automatically with `download_models: true` (see [Quick start](#quick-start--annotate-your-gses-of-interest)):

  | Repo ID | Base | Notes |
  |---|---|---|
  | [`jsoul/geo-perturbation-grouping-qwen3-4b`](https://huggingface.co/jsoul/geo-perturbation-grouping-qwen3-4b) | Qwen3-4B-Instruct-2507 | merged bf16 weights + a `Q8_0` GGUF |
  | [`jsoul/geo-perturbation-grouping-qwen3-30b-a3b`](https://huggingface.co/jsoul/geo-perturbation-grouping-qwen3-30b-a3b) | Qwen3-30B-A3B-Instruct-2507 | merged bf16 weights (larger, higher accuracy) |

- **Datasets**. Consume directly with a `download`-mode dataset entry (see [Dataset configuration](#dataset-configuration)): `jsoul/geo-perturbation-grouping-{train,test,production}`.

- **Normalisation model**. The gene / cell-line normalisation LLM, [`mistralai/Magistral-Small-2509`](https://huggingface.co/mistralai/Magistral-Small-2509) (public). Download it to `data/models/Magistral-Small-2509` or point `--norm_model` elsewhere. It is not fetched by `download_models`.

---

## Containers

Every process runs in a Singularity/Apptainer container pulled automatically from the GitHub Container Registry at runtime (see [`nextflow.config`](nextflow.config)). Nothing needs to be installed on the host beyond Nextflow and Singularity:

| Image | Processes |
|---|---|
| `oras://ghcr.io/soulj/download` | `DOWNLOAD_MODEL`, `DOWNLOAD_HF_DATASET`, `DOWNLOAD_METADATA`, `BUILD_GENE_DATABASE`, `DOWNLOAD_GENE_DATABASE`, `DOWNLOAD_ARCHS4_DATA`, `EXTRACT_ARCHS4_COUNTS`, `DOWNLOAD_ARRAYS`, `DOWNLOAD_PROBE_MAPS`, `COVERAGE_SUMMARY` |
| `oras://ghcr.io/soulj/llm` | `BUILD_HF_DATASET`, `RUN_MODELS`, `NORMALISE_GENES`, `CONFIRM_CELLLINES`, `FINETUNE_MODEL`, `ATLAS_NAME_RULES` |
| `oras://ghcr.io/soulj/text2term` | `BUILD_EFO_CACHE`, `NORMALISE_CELLLINES` |
| `oras://ghcr.io/soulj/r` | `NORMALISE_ARRAY`, `CALCULATE_SIGNATURE`, `EVALUATE_PREDICTIONS`, `DOWNLOAD_RNASEQ_COUNTS`, `ATLAS_INPUT`, `ATLAS_PROVENANCE`, `ATLAS_SIGNATURES` |
| `oras://ghcr.io/soulj/atlas-build` | `ATLAS_BUILD` |

All four are pinned to the `2026-07-08` tag in [`nextflow.config`](nextflow.config), so a run reproduces against the same images.

The `r` image is R 4.4.3 with `edgeR`, `limma`, `sva`, `org.Hs.eg.db`, `AnnotationDbi`, the tidyverse, `argparse`, `ggsci`, `cowplot` and `tidytext`, plus `wget`/`gunzip` for the counts download.

### Building the images

The recipes the published images are built from are in the repo:

| File | Image |
|---|---|
| [`downloadSingularity.def`](downloadSingularity.def) | `download`: `huggingface_hub[cli]`, GEOparse, pandas, datasets |
| [`requirements.txt`](requirements.txt) | `llm`: pinned unsloth / torch / transformers stack |

```bash
singularity build download.sif downloadSingularity.def
```

---

## HPC / SLURM configuration

Add an executor profile to `nextflow.config` (or a separate config passed with `-c`) for cluster execution. Example:

```groovy
process {
    executor = 'slurm'
    queue    = 'gpu'

    withName: 'RUN_MODELS' {
        clusterOptions = '--gres=gpu:1'
        memory = '64 GB'
        time   = '12h'
        cpus   = 1
    }

    withName: 'FINETUNE_MODEL' {
        clusterOptions = '--gres=gpu:1'
        memory = '128 GB'
        time   = '24h'
        cpus   =  1
    }

    withName: 'NORMALISE_GENES|CONFIRM_CELLLINES' {
        clusterOptions = '--gres=gpu:1'
        memory = '32 GB'
        time   = '4h'
        cpus   = 1
    }

    withName: 'DOWNLOAD_METADATA|BUILD_HF_DATASET|EVALUATE_PREDICTIONS|CALCULATE_SIGNATURE' {
        queue  = 'cpu'
        memory = '16 GB'
        time   = '2h'
        cpus   = 1
    }
}
```

---

## Testing

The pipeline ships with an [nf-test](https://www.nf-test.com/) suite under `tests/`:

```bash
nf-test test
```

Five of the 34 tests exercise `RUN_MODELS` and `FINETUNE_MODEL`, which load models through unsloth and therefore need an NVIDIA GPU. On a CPU-only machine they fail with `NotImplementedError: Unsloth currently only works on NVIDIA GPUs`. The other 29 need no GPU. Naming the GPU-free specs runs 28 of them (the 29th, `unknown mode fails with clear error`, shares `main.nf.test` with two GPU tests):

```bash
nf-test test tests/setup_workflow.nf.test tests/prepare_metadata.nf.test \
             tests/calculate_signature.nf.test tests/make_signatures_workflow.nf.test \
             tests/evaluate_predictions.nf.test tests/build_hf_dataset.nf.test \
             tests/download_metadata.nf.test tests/download_models.nf.test \
             tests/download_hf_dataset.nf.test tests/extract_archs4_counts.nf.test \
             tests/normalise_array.nf.test
```

The R-backed tests (`CALCULATE_SIGNATURE`, `EVALUATE_PREDICTIONS`, `NORMALISE_ARRAY`) pull the [`r` image](#containers) on first run, so the first invocation is slower while the container downloads.

---

## Citation

If you use LLM-GeoSig in your work, please cite:

> TODO

## Licence

MIT, see [LICENSE](LICENSE).
