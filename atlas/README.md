# Building the atlas

The perturbMatch atlas is three atlases (GEO RNA-seq, ARCHS4 RNA-seq and GEO microarray), each built with four methods (chrdir, chrdir_sva, limma and limma_sva). The pipeline makes it in two stages:

1. **Annotation**, which calls the models: `RUN_MODELS` groups the samples of each series, then `NORMALISE_GENES`, `NORMALISE_CELLLINES` and `CONFIRM_CELLLINES` map the gene and cell-line names. Language-model output varies with GPU type and batching, even at temperature 0, so this stage can't be repeated exactly.
2. **Atlas**, from the confirmed annotations onwards: `-entry ATLAS`. Every step is deterministic, so the same annotation bundle and counts give the same atlas.

The annotations behind the published atlas are deposited as the **annotation bundle**, so stage 2 can be rerun without GPUs.

## Running stage 2

```
nextflow run . -entry ATLAS --annotations <bundle> --counts_dir <counts> --atlas_dir <out>
```

`<counts>` holds the count files that `PREFETCH_COUNTS`, `EXTRACT_ARCHS4_COUNTS` and `NORMALISE_ARRAYS` write: `<GSE>_raw_counts_*.tsv*`, `<GSE>_archs4_counts.tsv*`, `<GSE>_array.tsv*` and `<GSE>_array.json`.

| Step | What it does |
|---|---|
| `ATLAS_NAME_RULES` | `scripts/apply_gene_name_rules.py` on each source and model |
| `ATLAS_INPUT` | `atlas/build_atlas_input.R`: the two-model consensus, curated groups, filters and sig_ids. `atlas/series_models.py` for the confidence label |
| `ATLAS_SIGNATURES` | `scripts/calculate_signature.R` for each group and source with counts, in batches fixed by GSE number |
| `ATLAS_BUILD` | `atlas/make-data.R` (with `coldata.R` and `utils.R`), one task per atlas, after `atlas/collect_signatures.py` |
| `ATLAS_PROVENANCE` | pipeline commit, run and input checksums, written into the metadata of every build |

The run refuses a checkout with uncommitted changes to tracked files, unless `--allow_uncommitted` is given. Either way, the number of changed files goes into the provenance.

## The annotation bundle

```
confirmed/<source>__<model>.tar.gz    CONFIRM_CELLLINES output: where stage 2 starts
raw/<source>__<model>.tar.gz          RUN_MODELS output: the table and raw text of each series
output_tokens.tsv                     output tokens per series and model, and whether the cap was hit
inputs/                               everything else stage 2 reads (MD5SUMS lists it)
MANIFEST.tsv                          file counts and md5 of each archive
```

Models: `qwen30b` is the fine-tuned Qwen3-30B-A3B-Instruct-2507 (`jsoul/geo-perturbation-grouping-qwen3-30b-a3b`), and `magistral` is Magistral-Small-2509. Both used a 12,000-token output cap.

| Source | Series |
|---|---|
| `geo_rnaseq` (GEO RNA-seq with GEO counts) | 6,086 |
| `archs4_rnaseq` (RNA-seq with ARCHS4 counts only) | 4,971 |
| `geo_array` (GEO microarray) | 4,622 |

`output_tokens.tsv` comes from `scripts/count_output_tokens.py`.

### Inputs

| File | What it is |
|---|---|
| `curated_training.groundtruth.txt`, `curated_test.groundtruth.txt`, `curated_postsep2025.txt` | the curated truth tables |
| `curated_postsep2025.groundtruth.txt` | cell-line IDs for the post-September 2025 set |
| `all_data.txt` | the keyword-search inventory: technology of curated series whose truth table gives none |
| `array_series.tsv` | the microarray series list |
| `identical_profiles.tsv` | array samples whose data is identical to another sample's |
| `cellline_efo_fill.tsv` | hand-filled cell-line IDs for curated groups |
| `Human.GRCh38.p13.annot.tsv` | NCBI gene annotation: the atlas genes |
| `ensembl_paralogs.tsv` | Ensembl paralogues, for the confidence label |
| `target_refs/` | HGNC, miRBase and circBase tables for the gene-name rules |
| `series_text.jsonl.gz` | each series' sample table from the model input, which the gene-name rules read |

## Rules applied in stage 2

`build_atlas_input.R` lists them in its header. One depends on the bundle: if a model hit its output cap on a series (`output_tokens.tsv`), all its groups for that series are dropped.

## Containers

Set in `nextflow.config`. `ATLAS_BUILD` uses `ghcr.io/soulj/atlas-build:2026-07-29` (R 4.5.3, HDF5Array 1.36.0).
