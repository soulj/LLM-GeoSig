# LLM-GEOSIG

A Nextflow pipeline for automated annotation of bulk RNA-seq experiments from GEO using large language models (LLMs), followed by differential gene expression signature generation. Starting from GEO series metadata, LLM-GEOSIG classifies samples into case/control groups, identifies the perturbed gene and perturbation type, normalises predicted gene symbols and cell lines against reference ontologies, and computes gene expression signatures ready for downstream analysis.

The fine-tuned annotation models and the curated datasets used in this work are published on the HuggingFace Hub - see [Data and container availability](#data-and-container-availability).

---

## Quick start - annotate your GSEs of interest

The most common use of the pipeline: download a fine-tuned annotation model, build a dataset from a list of GEO series, and run the model end-to-end (with `Magistral-Small-2509` performing gene/cell-line normalisation) to produce gene expression signatures.

**1. Clone and authenticate.** The models and datasets are private, so register your HuggingFace token as a Nextflow secret (used by the download steps):

```bash
git clone https://github.com/soulj/LLM-GEOSIG.git
cd LLM-GEOSIG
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

```bash
nextflow run . -entry DOWNLOAD_GENE_DB
```

Rebuilding it from NCBI instead takes several hours, see [Getting the gene database](#getting-the-gene-database).

**7. Get the gene annotation (once).** The consensus metadata carries an Entrez id per signature, taken from the GEO annotation of the build the count matrices are aligned to. Download it once (needs internet) into `data/metadata/`:

```bash
nextflow run . -entry DOWNLOAD_ANNOTATION
```

**8. Run:**

```bash
nextflow run . -params-file predict.yaml
```

This downloads GEO metadata for each accession, annotates case/control perturbation groups with the fine-tuned model, normalises gene symbols and cell lines, combines the models into one metadata table, then downloads RNA-seq counts and computes gene signatures under `results/signatures/`.

---

## Pipeline summary

LLM-GEOSIG has two modes:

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
      └── [predict]  Consensus sample metadata (PREPARE_CONSENSUS)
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
git clone https://github.com/soulj/LLM-GEOSIG.git
cd LLM-GEOSIG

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
  test: "data/metadata/curated_test.groundtruth.txt"  # local ground truth for scoring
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
| `counts_dir` | `data/counts` | RNA-seq count matrix downloads |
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

### Consensus metadata

In `predict` mode the per-model predictions are combined into one metadata table before signatures are computed. Predictions that assign the same samples to the same case and control groups become a single signature carrying the models that agreed, so an experiment both models call is computed once rather than once per model. Curated groupings can be appended so that manually annotated series are turned into signatures too.

| Parameter | Default | Description |
|---|---|---|
| `consensus_curated` | `[]` | Curated metadata files appended to the predictions |
| `series_inventory` | `data/metadata/rnaseq_series.txt` | RNA-seq GEO accessions, selects the RNA-seq series of the curated files |
| `gene_annotation` | `data/metadata/Human.GRCh38.p13.annot.tsv` | Annotation of the build the counts are aligned to, the source of `entrez_gene_id` |
| `gene_annotation_url` | GEO counts annotation | Fetched by `DOWNLOAD_ANNOTATION` |
| `model_labels` | `""` | `pattern=label` pairs shortening the model names taken from the prediction filenames |

```yaml
consensus_curated:
  - "data/metadata/curated_training.groundtruth.txt"
  - "data/metadata/curated_test.groundtruth.txt"
model_labels: "Magistral=Magistral,Qwen3=Qwen3-finetuned"
```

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
  test: "data/metadata/curated_test.groundtruth.txt"
```

### Curated files shipped with the repo

The Hub datasets carry the prompts. The labels live here, under `data/metadata/`:

A series can contribute more than one curated comparison, so rows exceed series.

| File | Series | Rows | Use |
|---|---|---|---|
| `curated_training.groundtruth.txt` | 2,999 | 3,739 | Curated groupings for the train + validation series; `consensus_curated` input |
| `curated_test.groundtruth.txt` | 300 | 403 | Curated groupings for the held-out test series; `metadata_map` and `consensus_curated` input |
| `rnaseq_series.txt` | 13,061 | 13,061 | RNA-seq GEO accessions (`series_inventory`), selects the RNA-seq series of the curated files |
| `tiny-test.txt` | 7 | 7 | Accessions used by [`tiny-test.yaml`](tiny-test.yaml) as a quick smoke test |

The `.groundtruth` files serve both `metadata_map` and `consensus_curated`; the extra `cell_line_gt_*` columns are read only by the benchmark scoring, so the consensus stage ignores them.

---

## Workflows

The default `nextflow run .` runs the `MAIN` workflow, routed by `mode`. The pipeline also has several named workflows that can be run standalone with `-entry`.

| Workflow | Entry | Description |
|---|---|---|
| *(default)* → `MAIN` | `nextflow run . -params-file …` | Full pipeline, routes to benchmark or predict on `mode` |
| `SETUP` | `-entry SETUP` | Download models and build/download datasets only |
| `FINETUNE_ONLY` | `-entry FINETUNE_ONLY` | Finetune models across seeds, ranks and learning rates (see [`finetune.yaml`](finetune.yaml)) |
| `RUN_SIG` | `-entry RUN_SIG` | Standalone signature generation from existing metadata + counts |
| `EVAL_ONLY` | `-entry EVAL_ONLY` | Re-score existing cell-line-confirmed predictions against ground truth |
| `BUILD_EFO` | `-entry BUILD_EFO` | Build the EFO + Cellosaurus cache for offline cell-line normalisation |
| `DOWNLOAD_GENE_DB` | `-entry DOWNLOAD_GENE_DB` | Download the prebuilt reference gene database for gene-symbol normalisation |
| `DOWNLOAD_ANNOTATION` | `-entry DOWNLOAD_ANNOTATION` | Download the GEO gene annotation the consensus metadata takes Entrez ids from |
| `BUILD_GENE_DB` | `-entry BUILD_GENE_DB` | Rebuild that gene database from NCBI (slow, only for a fresher snapshot) |

### Building the cell-line ontology cache

Cell-line normalisation needs a local ontology cache. Build it once (needs internet), then point `efo_cache` at the resulting `.cache` directory for offline runs:

```bash
nextflow run . -entry BUILD_EFO
```

### Getting the gene database

Gene-symbol normalisation needs a reference gene database derived from NCBI Gene. Get it once (needs internet); it is written to `data/gene_database` (pointed to by `norm_db`) and reused on every subsequent run.

Download the prebuilt database (~70 MB zip, ~125 MB unpacked). This is the recommended route:

```bash
nextflow run . -entry DOWNLOAD_GENE_DB
```

Point `gene_db_url` elsewhere to fetch a different snapshot. The archive must be a zip containing a single directory of `genes.json`, `genes.pkl`, `symbol_lookup.pkl` and `gene_index.faiss`.

Alternatively, rebuild it from NCBI Gene. This walks the whole human gene set through E-utilities and takes several hours, so only do it when you need a fresher snapshot than the prebuilt one:

```bash
nextflow run . -entry BUILD_GENE_DB
```

### Re-running evaluation on existing results

```bash
nextflow run . -entry EVAL_ONLY -params-file benchmark.yaml --cellline_normalised_dir results/cellline_normalised
```

This scores the `confirmed_cellline_normalised_results_*` folders, the `CONFIRM_CELLLINES` output that the benchmark path also feeds to `EVALUATE_PREDICTIONS`. The earlier `results/normalised` folders are not scored: they predate cell-line normalisation and carry no `cell_line_efo_id`, so cell-line accuracy would come back empty for every row rather than wrong.

The folders are named `confirmed_cellline_normalised_results_<model>_<dataset>`. Since either half can contain underscores, the dataset is recovered by matching the folder suffix against the names the run declares in `datasets` and `metadata_map`, so pass the same params file the predictions were produced with.

Ground truth comes from `metadata_map[<dataset>]` when set, otherwise from the `data/metadata/curated_<dataset>.groundtruth.txt` convention. If neither resolves the run stops with the dataset name and the path it looked for. The training set is one of the names that needs the map, because its file is `curated_training.groundtruth.txt` rather than `curated_train.groundtruth.txt`:

```yaml
metadata_map:
  train: "data/metadata/curated_training.groundtruth.txt"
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
└── counts/                                  # downloaded RNA-seq count matrices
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
| `oras://ghcr.io/soulj/download` | `DOWNLOAD_MODEL`, `DOWNLOAD_HF_DATASET`, `DOWNLOAD_METADATA`, `DOWNLOAD_GENE_ANNOTATION`, `BUILD_GENE_DATABASE`, `DOWNLOAD_GENE_DATABASE` |
| `oras://ghcr.io/soulj/llm` | `BUILD_HF_DATASET`, `RUN_MODELS`, `NORMALISE_GENES`, `CONFIRM_CELLLINES`, `FINETUNE_MODEL` |
| `oras://ghcr.io/soulj/text2term` | `BUILD_EFO_CACHE`, `NORMALISE_CELLLINES` |
| `oras://ghcr.io/soulj/r` | `PREPARE_CONSENSUS`, `CALCULATE_SIGNATURE`, `EVALUATE_PREDICTIONS`, `DOWNLOAD_RNASEQ_COUNTS` |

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

Five of the 24 tests exercise `RUN_MODELS` and `FINETUNE_MODEL`, which load models through unsloth and therefore need an NVIDIA GPU. On a CPU-only machine they fail with `NotImplementedError: Unsloth currently only works on NVIDIA GPUs`. The other 19 pass without one. Naming the GPU-free specs runs 18 of them (the 19th, `unknown mode fails with clear error`, shares `main.nf.test` with two GPU tests):

```bash
nf-test test tests/setup_workflow.nf.test tests/prepare_consensus.nf.test \
             tests/calculate_signature.nf.test tests/make_signatures_workflow.nf.test \
             tests/evaluate_predictions.nf.test tests/build_hf_dataset.nf.test \
             tests/download_metadata.nf.test tests/download_models.nf.test \
             tests/download_hf_dataset.nf.test
```

The R-backed tests (`CALCULATE_SIGNATURE`, `EVALUATE_PREDICTIONS`, `PREPARE_CONSENSUS`) pull the [`r` image](#containers) on first run, so the first invocation is slower while the container downloads.

---

## Citation

If you use LLM-GEOSIG in your work, please cite:

> TODO
</content>
</invoke>
