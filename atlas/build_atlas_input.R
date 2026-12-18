# Builds the atlas input: one row per case/control group, the signature
# metadata that the signature step reads. Each row is tried against every
# source (GEO counts, ARCHS4, GEO arrays), so one file gives the three atlases.
#
# LLM groups come from the confirmed cell-line folders, one per source and
# model, after apply_gene_name_rules.py, which names them <source>__<model>.
# Groups the two models give the same
# samples are one signature, and `model` lists the models that found it:
# "Qwen3-finetuned, Magistral", one model alone, or "curated".
#
# Curated groups come from the truth tables. A series with curated groups takes
# only those, so LLM groups for it are dropped.
#
# Rules applied to every row:
#   - at least two case and two control samples and none in both arms, counting
#     samples with identical expression data as one
#   - a target the gene normaliser resolved, with the symbol its Entrez ID has
#     in the atlas gene list
#   - one gene per model for a set of samples
#   - no groups from a model that ran to its token limit on the series
#   - curated cell lines take an ID from the truth tables, then from LLM rows
#     with the same name, then from efo_fill
#
# The set column is the source for LLM groups, and the split for curated ones.
#
# usage: Rscript build_atlas_input.R out=<tsv> truth_dir=<dir> postsep_truth=<file>
#          efo_fill=<file> inventory=<file> array_series=<file> identical_profiles=<file>
#          gene_annotation=<file> output_tokens=<file> <prediction folder>...
#
# truth_dir           holds curated_training.groundtruth.txt, curated_test.groundtruth.txt
#                     and curated_postsep2025.txt
# postsep_truth       cell-line IDs for the post-September 2025 set, matched on samples
# inventory           technology per series (all_data.txt), for curated series
#                     whose truth table gives none
# array_series        the microarray series list, likewise
# identical_profiles  array samples whose data is identical to another sample's
# output_tokens       output tokens per series and model, from count_output_tokens.py
# out: <out>, plus <out>_dropped.tsv listing removed groups and why

library(dplyr)
library(purrr)
library(readr)
library(stringr)

argv <- commandArgs(trailingOnly = TRUE)
named <- grepl("^[a-z_]+=", argv)
opt <- setNames(sub("^[^=]*=", "", argv[named]), sub("=.*$", "", argv[named]))
prediction_dirs <- argv[!named]
needed <- c("out", "truth_dir", "postsep_truth", "efo_fill", "inventory", "array_series",
            "identical_profiles", "gene_annotation", "output_tokens")
if (length(setdiff(needed, names(opt))) || !length(prediction_dirs)) {
  stop("usage: Rscript build_atlas_input.R ", paste0(needed, "=", collapse = " "),
       " <prediction folder>...")
}
output <- opt[["out"]]
efo_fill_file <- opt[["efo_fill"]]
postsep_truth_file <- opt[["postsep_truth"]]
# Array samples with the same expression profile as another sample (mostly two-colour slides)
identical_file <- opt[["identical_profiles"]]
truth_file <- function(name) file.path(opt[["truth_dir"]], name)

# Model names are only in the filenames. Order here is the order in `model`.
model_labels <- c(
  "geo-perturbation-grouping-qwen3-30b" = "Qwen3-finetuned",
  "Qwen3-30B-A3B-Instruct-2507_r16" = "Qwen3-finetuned",
  "Magistral" = "Magistral"
)
model_order <- unique(unname(model_labels))
# When both models give a group but name different genes, the gene comes from
# the first model here whose target resolved. Magistral was more often right on
# such groups in the curated series.
gene_order <- c("Magistral", "Qwen3-finetuned")
stopifnot(setequal(gene_order, model_order))

# Technology of a curated series without one in its truth table: the
# keyword-search inventory, then the array series list. Anything else is RNA-seq.
inventory <- read_tsv(opt[["inventory"]], col_types = cols(.default = "c"))
array_series <- union(
  inventory$gse[inventory$type == "microarray"],
  read_tsv(opt[["array_series"]], col_types = cols(.default = "c"))$accession
)
series_technology <- function(accession) {
  if_else(accession %in% array_series, "microarray", "RNA-seq")
}

sort_ids <- function(x) {
  vapply(strsplit(x, ","), function(ids) paste(sort(trimws(ids)), collapse = ","), "")
}

n_samples <- function(x) lengths(strsplit(x, ","))

arms_overlap <- function(a, b) {
  map2_lgl(strsplit(a, ","), strsplit(b, ","), \(x, y) length(intersect(x, y)) > 0)
}

# Samples as distinct expression profiles: a sample whose data is identical to
# another's counts as that sample
identical <- read_tsv(identical_file, col_types = cols(.default = "c"))
profile_of <- setNames(identical$profile, identical$gsm)
as_profiles <- function(x) {
  vapply(strsplit(x, ","), function(ids) {
    p <- unname(profile_of[ids])
    paste(unique(coalesce(p, ids)), collapse = ",")
  }, "")
}

# Model output only: sorted, unique GEO sample IDs, without stray tokens
clean_ids <- function(x) {
  vapply(strsplit(x, ","), function(ids) {
    ids <- unique(trimws(ids))
    paste(sort(ids[grepl("^GSM[0-9]+$", ids)]), collapse = ",")
  }, "")
}
# A model stuck in a loop fills the token limit with about 1,300 sample IDs
max_arm_ids <- 500
# Series where a model ran to its token limit. All of that model's groups for
# the series go, not only the oversized ones.
token_models <- c(qwen30b = "Qwen3-finetuned", magistral = "Magistral")
overran <- read_tsv(opt[["output_tokens"]], col_types = cols(.default = "c")) |>
  filter(hit_cap == "1") |>
  transmute(set = source, model = unname(token_models[model]), accession)
stopifnot(!anyNA(overran$model))

normalise_pert_type <- function(x) {
  x <- tolower(trimws(x))
  case_when(
    x %in% c("overexpression", "oe", "oe (overexpression)") ~ "OE",
    x %in% c("sgrna", "crispr", "knockout", "ko") ~ "KO",
    x %in% c("knockdown", "sirna", "shrna", "rnai", "kd") ~ "KD",
    TRUE ~ toupper(x)
  )
}

norm_label <- function(x) gsub("[^a-z0-9]", "", tolower(x))

blank_to_na <- function(x) na_if(trimws(x), "")

dropped <- list()
drop_rows <- function(df, keep, reason) {
  keep <- coalesce(rlang::eval_tidy(rlang::enquo(keep), df), FALSE)
  if (any(!keep)) {
    dropped[[length(dropped) + 1]] <<- mutate(df[!keep, ], reason = reason)
  }
  df[keep, ]
}

# Curated truth -----------------------------------------------------------------

# Entrez ID is the atlas gene identifier. A resolved target, curated or LLM,
# takes the symbol its Entrez ID has in the atlas gene list
annot <- read_tsv(opt[["gene_annotation"]], col_types = cols(.default = "c")) |>
  distinct(GeneID, .keep_all = TRUE)
symbol_of <- setNames(annot$Symbol, annot$GeneID)

truth_cols <- cols(.default = "c")

training <- read_tsv(truth_file("curated_training.groundtruth.txt"), col_types = truth_cols) |>
  mutate(set = if_else(validation == "TRUE", "validation", "training"))
test <- read_tsv(truth_file("curated_test.groundtruth.txt"), col_types = truth_cols) |>
  mutate(set = "test")

# The corrected post-September 2025 table has no cell-line IDs, so they come
# from postsep_truth, matched on samples.
postsep_efo <- read_tsv(postsep_truth_file, col_types = truth_cols) |>
  filter(controlSamples != "no group") |>
  transmute(key = paste(accession, sort_ids(controlSamples), sort_ids(caseSamples)),
            cell_line_gt_efo_id, cell_line_gt_efo_label) |>
  distinct(key, .keep_all = TRUE)
postsep <- read_tsv(truth_file("curated_postsep2025.txt"), col_types = truth_cols) |>
  mutate(key = paste(accession, sort_ids(controlSamples), sort_ids(caseSamples)),
         set = "postsep2025") |>
  left_join(postsep_efo, by = "key") |>
  select(-key)

truth <- bind_rows(training, test, postsep)
curated_series <- unique(truth$accession)

curated <- truth |>
  filter(controlSamples != "no group") |>
  transmute(
    pert_symbol, pert_type = normalise_pert_type(pert_type), accession,
    control_samples = sort_ids(controlSamples), case_samples = sort_ids(caseSamples),
    technology = coalesce(na_if(technology, "NA"), series_technology(accession)),
    cell_line, model = "curated", set,
    target_id, entrez_id, biotype, host_gene,
    cell_line_efo_id = blank_to_na(cell_line_gt_efo_id),
    cell_line_efo_label = blank_to_na(cell_line_gt_efo_label)
  ) |>
  mutate(across(c(target_id, entrez_id, biotype, host_gene), \(x) na_if(x, "NA"))) |>
  # The same group can sit in two truth tables (validation is part of training)
  distinct(accession, control_samples, case_samples, .keep_all = TRUE) |>
  # Some curated rows use a newer HGNC symbol (HEMK2, TMT1B) than the gene list
  mutate(pert_symbol = coalesce(unname(symbol_of[entrez_id]), pert_symbol))

# LLM predictions -----------------------------------------------------------------

model_from_file <- function(path) {
  hit <- names(model_labels)[str_detect(basename(path), fixed(names(model_labels)))]
  if (length(hit) == 0) stop("No model label for ", basename(path))
  model_labels[[hit[1]]]
}

read_folder <- function(folder) {
  files <- list.files(folder, pattern = "^normalized_GSE.*\\.tsv$", full.names = TRUE)
  if (length(files) == 0) stop("No prediction files in ", folder)
  source <- sub("__.*$", "", basename(normalizePath(folder)))

  map(files, function(f) {
    df <- read_tsv(f, col_types = cols(.default = "c"), progress = FALSE)
    if (nrow(df) == 0 || !"case" %in% names(df)) return(NULL)
    missing <- setdiff(c("target_id", "entrez_id", "biotype", "host_gene",
                         "cell_line_efo_id", "cell_line_efo_label"), names(df))
    if (length(missing) > 0) {
      stop(basename(f), " has no ", paste(missing, collapse = ", "),
           ". Re-run the gene and cell-line normalisers on this folder.")
    }
    df |>
      drop_rows(pmax(n_samples(control), n_samples(case)) <= max_arm_ids, "runaway sample list") |>
      transmute(
        pert_symbol = coalesce(unname(symbol_of[entrez_id]), normalized_gene),
        pert_type = normalise_pert_type(pert_type),
        accession = str_extract(basename(f), "GSE\\d+"),
        control_samples = clean_ids(control), case_samples = clean_ids(case),
        cell_line, model = model_from_file(f), set = source,
        across(c(target_id, entrez_id, biotype, host_gene,
                 cell_line_efo_id, cell_line_efo_label), blank_to_na)
      )
  }) |>
    list_rbind()
}

predictions <- map(prediction_dirs, read_folder) |>
  list_rbind() |>
  drop_rows(!accession %in% curated_series, "series has curated truth") |>
  drop_rows(!paste(set, model, accession) %in% paste(overran$set, overran$model, overran$accession),
            "model ran to its token limit on the series")

# One model can list the same samples more than once, each time with another
# gene (a combined knockdown, or one row per member of a gene family). That is
# not a single-gene perturbation, so all of that model's rows for the group go.
# If the other model gave the group one gene, its row stays.
predictions <- predictions |>
  group_by(model, accession, control_samples, case_samples) |>
  mutate(n_genes = n_distinct(coalesce(target_id, pert_symbol))) |>
  ungroup() |>
  drop_rows(n_genes == 1, "one model gave several genes for the same samples") |>
  select(-n_genes)

# Within a group, the two models can name different genes or types. A resolved
# target beats an unresolved one, then the order of model_order decides. Where
# the genes differ, the gene and its perturbation type follow gene_order
# instead. The other fields, such as the cell line, keep model_order.
gene_fields <- c("pert_symbol", "pert_type", "target_id", "entrez_id", "biotype", "host_gene")
first_by <- function(order) {
  predictions |>
    mutate(rank = match(model, order) + if_else(is.na(target_id), 10L, 0L)) |>
    arrange(rank) |>
    group_by(accession, control_samples, case_samples)
}
gene_choice <- first_by(gene_order) |>
  summarise(across(all_of(gene_fields), first), .groups = "drop")
consensus <- first_by(model_order) |>
  summarise(
    gene_disagrees = n_distinct(coalesce(target_id, pert_symbol)) > 1,
    model = paste(model_order[model_order %in% model], collapse = ", "),
    set = paste(sort(unique(set)), collapse = ","),
    across(c(pert_symbol, pert_type, cell_line, target_id, entrez_id, biotype,
             host_gene, cell_line_efo_id, cell_line_efo_label), first),
    .groups = "drop"
  )
swap <- consensus$gene_disagrees
key <- \(d) paste(d$accession, d$control_samples, d$case_samples)
idx <- match(key(consensus)[swap], key(gene_choice))
stopifnot(!anyNA(idx))
consensus[swap, gene_fields] <- gene_choice[idx, gene_fields]
consensus <- mutate(consensus, technology = if_else(set == "geo_array", "microarray", "RNA-seq"))

# Curated cell-line IDs -------------------------------------------------------------

llm_ids <- predictions |>
  filter(!is.na(cell_line_efo_id))
llm_by_name <- llm_ids |>
  count(name_key = norm_label(cell_line), cell_line_efo_id) |>
  slice_max(n, n = 1, with_ties = FALSE, by = name_key) |>
  select(name_key, llm_id = cell_line_efo_id)
# One label per ID, so a filled curated row reads the same as an LLM row
label_by_id <- llm_ids |>
  count(cell_line_efo_id, cell_line_efo_label) |>
  slice_max(n, n = 1, with_ties = FALSE, by = cell_line_efo_id) |>
  select(cell_line_efo_id, llm_label = cell_line_efo_label)
hand <- read_tsv(efo_fill_file, col_types = cols(.default = "c")) |>
  select(cell_line, hand_id = cell_line_efo_id, hand_label = cell_line_efo_label)

curated <- curated |>
  mutate(name_key = norm_label(cell_line)) |>
  left_join(llm_by_name, by = "name_key") |>
  left_join(hand, by = "cell_line") |>
  mutate(
    cell_line_efo_label = case_when(
      !is.na(cell_line_efo_id) ~ cell_line_efo_label,
      !is.na(llm_id) ~ NA_character_,
      TRUE ~ hand_label
    ),
    cell_line_efo_id = coalesce(cell_line_efo_id, llm_id, hand_id)
  ) |>
  left_join(label_by_id, by = "cell_line_efo_id") |>
  mutate(cell_line_efo_label = coalesce(llm_label, cell_line_efo_label)) |>
  select(-name_key, -llm_id, -hand_id, -hand_label, -llm_label)

# Filters and IDs -----------------------------------------------------------------------

atlas <- bind_rows(consensus, curated) |>
  drop_rows(n_samples(control_samples) >= 2 & n_samples(case_samples) >= 2,
            "fewer than two samples in an arm") |>
  drop_rows(!arms_overlap(control_samples, case_samples), "case and control share samples") |>
  drop_rows(!arms_overlap(as_profiles(control_samples), as_profiles(case_samples)),
            "case and control share an expression profile") |>
  drop_rows(n_samples(as_profiles(control_samples)) >= 2 & n_samples(as_profiles(case_samples)) >= 2,
            "fewer than two distinct profiles in an arm") |>
  drop_rows(!is.na(target_id), "no resolved target") |>
  arrange(accession, case_samples, control_samples) |>
  mutate(sig_id = gsub("[^A-Za-z0-9_.-]", "_",
                       paste0(accession, "_", pert_symbol, "_", pert_type, "_", row_number())),
         .by = c(accession, pert_symbol, pert_type)) |>
  transmute(
    sig_id, pert_symbol, pert_id = paste0(pert_symbol, "_", pert_type), pert_type,
    accession, control_samples, case_samples, technology, cell_line, model,
    entrez_gene_id = entrez_id, target_id, biotype, host_gene,
    cell_line_efo_id, cell_line_efo_label, set,
    gene_disagrees = coalesce(gene_disagrees, FALSE)
  )

stopifnot(!anyDuplicated(atlas$sig_id),
          !anyDuplicated(select(atlas, accession, control_samples, case_samples)))

write_tsv(atlas, output, na = "")
dropped_file <- sub("(\\.tsv)?$", "_dropped.tsv", output)
write_tsv(bind_rows(dropped), dropped_file, na = "")

message(sprintf("Wrote %d groups from %d series to %s", nrow(atlas),
                n_distinct(atlas$accession), output))
print(count(atlas, technology, model))
print(count(atlas, biotype, sort = TRUE))
message(sprintf("%d LLM groups where the models name different genes", sum(atlas$gene_disagrees)))
message(sprintf("%d curated groups without a cell-line ID",
                sum(atlas$model == "curated" & is.na(atlas$cell_line_efo_id))))
message("Dropped (details in ", dropped_file, "):")
print(count(bind_rows(dropped), reason))
