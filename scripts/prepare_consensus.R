#!/usr/bin/env Rscript
#
# Combine the per-model predictions from CONFIRM_CELLLINES into the signature
# metadata that RUN_SIG consumes as params.sample_metadata_files.
#
# Predictions from different models that assign the same samples to the same
# case and control groups describe one experiment, so they are collapsed into a
# single signature carrying the models that agreed. Curated groupings behind the
# training and test datasets are appended so that the manually annotated series
# are also turned into signatures.
#
# The gene annotation is the GEO RNA-seq counts annotation of the build the
# count matrices are aligned to, https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz
#
# Example:
#   Rscript scripts/prepare_consensus.R \
#       --prediction_folder results/cellline_normalised/confirmed_cellline_normalised_results_production \
#       --curated data/metadata/curated_training.groundtruth.txt,data/metadata/curated_test.groundtruth.txt \
#       --series_inventory data/metadata/rnaseq_series.txt \
#       --gene_annotation data/metadata/Human.GRCh38.p13.annot.tsv \
#       --model_labels "Magistral=Magistral,Qwen3=Qwen3-finetuned" \
#       --output data/metadata/final_production.txt

library(dplyr)
library(stringr)
library(purrr)
library(readr)
library(argparse)

parser <- ArgumentParser(
  description = "Combine per-model predictions into signature metadata"
)

parser$add_argument(
  "--prediction_folder",
  required = TRUE,
  help = "Comma separated CONFIRM_CELLLINES output folders"
)

parser$add_argument(
  "--curated",
  default = "",
  help = "Comma separated curated metadata files to append"
)

parser$add_argument(
  "--series_inventory",
  default = "",
  help = paste(
    "One-column TSV of RNA-seq GEO accessions under a gse header, used to keep",
    "the RNA-seq series of the curated files. Required with --curated"
  )
)

parser$add_argument(
  "--gene_annotation",
  required = TRUE,
  help = "NCBI GRCh38.p13 annotation TSV, the GeneID source for entrez_gene_id"
)

parser$add_argument(
  "--model_labels",
  default = "",
  help = paste(
    "Comma separated pattern=label pairs shortening the model names taken from",
    "the prediction filenames, e.g. Magistral=Magistral,Qwen3=Qwen3-finetuned"
  )
)

parser$add_argument("--output", required = TRUE)

args <- parser$parse_args()

split_arg <- function(x) {
  if (!nzchar(x)) return(character(0))
  trimws(str_split(x, ",")[[1]])
}

# Sample order carries no meaning and differs between models, so sort before
# groups are compared
split_sort <- function(x) {
  str_split(x, ",")[[1]] |> trimws() |> sort() |> paste(collapse = ",")
}

normalise_pert_type <- function(pert_type) {
  pert_type <- tolower(trimws(pert_type))
  if (pert_type %in% c("overexpression", "oe")) return("OE")
  if (pert_type %in% c("sgrna", "crispr", "knockout", "ko")) return("KO")
  if (pert_type %in% c("knockdown", "sirna", "shrna", "rnai", "kd")) return("KD")
  toupper(pert_type)
}

# Descriptive fields that disagree between models are kept side by side rather
# than one being picked arbitrarily
collapse_values <- function(x) {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (!length(x)) return(NA_character_)
  str_flatten(x, collapse = ", ")
}

# The gene and the perturbation type name the signature and drive the Entrez
# lookup, so a disagreement is settled on the majority call instead. Ties fall
# to the first prediction read, which is stable because the folders are listed
# in sorted order
resolve_value <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  counts <- table(factor(x, levels = unique(x)))
  names(counts)[[which.max(counts)]]
}

# Prediction filenames are normalized_<accession>_<model>_<prompt variant>.tsv,
# and the model is the only record of which run a row came from
model_from_file <- function(path, labels) {
  model <- basename(path) |>
    str_remove("^normalized_") |>
    str_remove("\\.tsv$") |>
    str_remove("^GSE\\d+_") |>
    str_remove("_keep(title|summary)$")

  for (pattern in names(labels)) {
    if (str_detect(model, fixed(pattern))) return(labels[[pattern]])
  }

  model
}

parse_labels <- function(x) {
  pairs <- split_arg(x)
  if (!length(pairs)) return(list())
  parts <- str_split_fixed(pairs, "=", 2)
  set_names(as.list(parts[, 2]), parts[, 1])
}

model_labels <- parse_labels(args$model_labels)

read_predictions <- function(folder) {
  files <- list.files(
    folder,
    pattern = "^normalized_.*\\.tsv$",
    full.names = TRUE
  )

  if (!length(files)) {
    stop("No prediction files found in: ", folder)
  }

  map(files, function(f) {
    # Everything is read as text so that columns that are empty in one series
    # and populated in another still bind together
    results <- read_tsv(
      f,
      show_col_types = FALSE,
      progress = FALSE,
      col_types = cols(.default = col_character())
    )

    # A series the model returned no groups for is written as a stub
    required <- c("normalized_gene", "pert_type", "control", "case", "cell_line")

    if (!nrow(results) || !all(required %in% names(results))) {
      message("Skipping ", basename(f), ", no predictions")
      return(NULL)
    }

    # The EFO columns are absent if a run stopped before cell-line normalisation
    for (column in c("cell_line_efo_id", "cell_line_efo_label")) {
      if (!column %in% names(results)) results[[column]] <- NA_character_
    }

    results |>
      transmute(
        pert_symbol = normalized_gene,
        pert_type = map_chr(pert_type, normalise_pert_type),
        accession = str_extract(basename(f), "GSE\\d+"),
        control_samples = map_chr(control, split_sort),
        case_samples = map_chr(case, split_sort),
        cell_line = cell_line,
        model = model_from_file(f, model_labels),
        cell_line_efo_id = cell_line_efo_id,
        cell_line_efo_label = cell_line_efo_label
      )
  }) |>
    list_rbind()
}

predictions <- map(split_arg(args$prediction_folder), read_predictions) |>
  list_rbind()

# Both limma and the characteristic direction need replicates on each side
predictions <- predictions |>
  filter(str_detect(control_samples, ","), str_detect(case_samples, ","))

consensus <- predictions |>
  group_by(control_samples, case_samples) |>
  summarise(
    pert_symbol = resolve_value(pert_symbol),
    pert_type = resolve_value(pert_type),
    accession = resolve_value(accession),
    cell_line = collapse_values(cell_line),
    model = collapse_values(model),
    cell_line_efo_id = collapse_values(cell_line_efo_id),
    cell_line_efo_label = collapse_values(cell_line_efo_label),
    .groups = "drop"
  )

## Curated groupings

read_curated <- function(files, rnaseq_series) {
  map(files, function(f) {
    curated <- read_tsv(f, show_col_types = FALSE, progress = FALSE)

    curated |>
      filter(
        accession %in% rnaseq_series,
        str_detect(controlSamples, ","),
        str_detect(caseSamples, ",")
      ) |>
      transmute(
        pert_symbol = pert_symbol,
        pert_type = map_chr(pert_type, normalise_pert_type),
        accession = accession,
        control_samples = map_chr(controlSamples, split_sort),
        case_samples = map_chr(caseSamples, split_sort),
        cell_line = cell_line,
        model = "curated",
        cell_line_efo_id = NA_character_,
        cell_line_efo_label = NA_character_
      )
  }) |>
    list_rbind()
}

curated_files <- split_arg(args$curated)

if (length(curated_files)) {
  if (!nzchar(args$series_inventory)) {
    stop("--series_inventory is required with --curated")
  }

  # The curated files have no usable technology column, and only RNA-seq series
  # have the count matrices the signatures are computed from
  inventory <- read_tsv(
    args$series_inventory,
    show_col_types = FALSE,
    progress = FALSE
  )

  rnaseq_series <- unique(inventory$gse)

  consensus <- bind_rows(consensus, read_curated(curated_files, rnaseq_series))
}

unnamed <- is.na(consensus$pert_symbol)

if (any(unnamed)) {
  message("Dropping ", sum(unnamed), " group(s) with no perturbed gene")
  consensus <- consensus[!unnamed, ]
}

## Identifiers and gene annotation

# Entrez ids come from the annotation of the build the counts are aligned to, so
# that they index the rows of the assembled signature matrices
gene_annotation <- read_tsv(
  args$gene_annotation,
  show_col_types = FALSE,
  progress = FALSE,
  col_types = cols(GeneID = col_character(), Symbol = col_character())
)

gene_map <- gene_annotation |>
  select(pert_symbol = Symbol, entrez_gene_id = GeneID) |>
  filter(!is.na(pert_symbol)) |>
  distinct(pert_symbol, .keep_all = TRUE)

# A signature is written to <sig_id>.txt, so ids that repeat would overwrite
# each other. The suffix separates the experiments of one series that perturb
# the same gene in the same way
final_metadata <- consensus |>
  arrange(case_samples, control_samples) |>
  mutate(
    pert_id = paste0(pert_symbol, "_", pert_type),
    technology = "RNA-seq"
  ) |>
  group_by(accession, pert_symbol, pert_type) |>
  mutate(
    sig_id = paste0(accession, "_", pert_symbol, "_", pert_type, "_", row_number())
  ) |>
  ungroup() |>
  left_join(gene_map, by = "pert_symbol") |>
  select(
    sig_id,
    pert_symbol,
    pert_id,
    pert_type,
    accession,
    control_samples,
    case_samples,
    technology,
    cell_line,
    model,
    entrez_gene_id,
    cell_line_efo_id,
    cell_line_efo_label
  )

stopifnot(!anyDuplicated(final_metadata$sig_id))

write_tsv(final_metadata, args$output, na = "")

message(
  "Wrote ", nrow(final_metadata), " signatures to ", args$output, ", ",
  sum(is.na(final_metadata$entrez_gene_id)), " without an Entrez id"
)
