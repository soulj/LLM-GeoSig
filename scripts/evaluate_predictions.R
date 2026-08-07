# Required libraries
library(readr)
library(dplyr)
library(stringr)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(tidyverse)
library(conflicted)
library(ggsci)
library(cowplot)
library(tidytext)
library(argparse)

conflicts_prefer(dplyr::filter)
conflict_prefer("select", "dplyr")
conflicts_prefer(base::intersect)

parser <- ArgumentParser(description = "Evaluate LLM predictions against ground truth and produce summary metrics and figures")

parser$add_argument(
  "--truth",
  required = TRUE,
  help = "Path to ground truth TSV file"
)
parser$add_argument(
  "--prediction_folders",
  required = TRUE,
  help = "Folders containing model prediction TSV files"
)
parser$add_argument(
  "--outdir",
  required = TRUE,
  help = "Folder that all outputs will be written to"
)

args <- parser$parse_args()


# Normalize perturbation types
normalise_pert_type <- function(pert_type) {
  pert_type <- tolower(pert_type)
  if(is.na(pert_type)) return(NA)
  if (pert_type == "overexpression") return("OE")
  if (pert_type %in% c("sgRNA","CRISPR","knockout")) return("KO")
  if (pert_type %in% c("knockdown","sirna","shrna","rnai")) return("KD")
  return(toupper(pert_type))
}


# Normalise a label for lexical comparison, mirroring co.norm() in
# scripts/cellline_ontology.py so 'HCT-116', 'HCT 116' and 'HCT116' collide.
norm_label <- function(x) {
  if (is.null(x)) return("")
  x <- tolower(as.character(x))
  x[is.na(x)] <- ""
  gsub("[^a-z0-9]", "", x)
}

blank <- function(x) {
  is.null(x) || length(x) == 0 || is.na(x) || !nzchar(trimws(as.character(x)))
}

# The curated ground truth only carries a cell line where the curation resolved
# one. Rows tagged kind "none" have nothing to compare against, so they are
# dropped from the normalised cell-line denominator rather than scored as misses.
cellline_evaluable <- function(truth_row) {
  if (is.null(truth_row$cell_line_gt_efo_id)) return(FALSE)
  if (blank(truth_row$cell_line_gt_efo_id)) return(FALSE)
  !identical(tolower(as.character(truth_row$cell_line_gt_kind)), "none")
}

# Ontology-level cell line comparison: exact CURIE first, then a normalised
# label fallback. The fallback matters because EFO and Cellosaurus both carry
# many lines, so the same entity can legitimately normalise to either branch
# (HEK293T is CVCL:0063 and EFO:0001082) and an ID-only test would call that a
# miss. Entity kind is deliberately not required to agree - it is written to
# results.txt for post-hoc breakdown instead.
cellline_normalised_match <- function(pred_row, truth_row) {
  if (!cellline_evaluable(truth_row)) return(NA)
  if (is.null(pred_row$cell_line_efo_id)) return(NA)
  if (!blank(pred_row$cell_line_efo_id) &&
      identical(as.character(pred_row$cell_line_efo_id),
                as.character(truth_row$cell_line_gt_efo_id))) {
    return(TRUE)
  }
  pred_label <- norm_label(pred_row$cell_line_efo_label)
  truth_label <- norm_label(truth_row$cell_line_gt_efo_label)
  return(nzchar(pred_label) && pred_label == truth_label)
}

# Compute overlap between GSM IDs
gsm_overlap <- function(pred, truth) {
  pred_ids <- unlist(strsplit(pred, ","))
  truth_ids <- unlist(strsplit(truth, ","))
  intersect_len <- length(intersect(pred_ids, truth_ids))
  union_len <- length(unique(c(pred_ids, truth_ids)))
  if (union_len == 0) return(NA)
  return(intersect_len / union_len)
}

# Compare predicted row to truth row
compare_rows <- function(pred_row, truth_row) {

  control_overlap <- gsm_overlap(pred_row$control, truth_row$controlSamples)
  case_overlap <- gsm_overlap(pred_row$case, truth_row$caseSamples)

  return(data.frame(control_overlap = control_overlap,
                    case_overlap = case_overlap
  ))
}

# Main evaluation function
evaluate_predictions <- function(predictions, truth) {


  predictions_base <- basename(predictions)
  predictions_base <- gsub(x=predictions_base,"normalized_" ,"")


  accession_id <- word(predictions_base, 1, sep = "_")
  model_name <- gsub(x=predictions_base,"_nothink" ,"nothink") %>%
    word(., 2,-1, sep = "_") %>%
    gsub(x=., ".tsv","")

  predictions <- read.delim(predictions)

  # read.delim infers a column type per file, so cell_line_map_score comes back
  # numeric where every row scored and character where any row is blank. Force
  # the cell-line columns to character or bind_rows() fails across models.
  for (col in grep("^cell_line", colnames(predictions), value = TRUE)) {
    predictions[[col]] <- as.character(predictions[[col]])
  }

  predictions <- predictions[ grepl(",",predictions$control) & grepl(",",predictions$case),]
  predictions[is.na(predictions)] <- "no groups found"

  # Remove cases where the LLM is just repeating predictions as easily filtered
  predictions <- predictions[ !duplicated(predictions),]

  # Get the ground truth for that accession
  truth_subset <- truth[truth$accession == accession_id, ]

  # Standardise the ground truth labels
  truth_subset$controlSamples[truth_subset$controlSamples == "no group"] <- "no groups found"
  truth_subset$caseSamples[truth_subset$caseSamples == "no group"] <- "no groups found"

  # Cases where prediction is missing from ground truth
  if (nrow(truth_subset) == 0) {
    if (nrow(predictions) == 0) {
      # No predictions + no truth (but not explicitly labelled as no group) = correct prediction of no groups
      return(data.frame(
        accession_id = accession_id,
        model = model_name,
        pred_index = "no prediction",
        truth_index = "no truth group",
        best_case_overlap = 1,
        best_control_overlap = 1,
        total_sample_overlap = 1,
        gene_match = TRUE,
        normalised_gene_match = TRUE,
        cell_line_match = TRUE,
        normalised_cell_line_match = NA,
        cell_line_evaluable = FALSE,
        pert_type_match = TRUE,
        all_metadata_match = TRUE
      ))
    } else {
      # Predictions exist but missing from ground truth = incorrect
      return(data.frame(
        accession_id = accession_id,
        model = model_name,
        pred_index = as.character(1:nrow(predictions)),
        truth_index = "no truth group",
        best_case_overlap = 0,
        best_control_overlap = 0,
        total_sample_overlap = 0,
        gene_match = FALSE,
        normalised_gene_match = TRUE,
        cell_line_match = FALSE,
        normalised_cell_line_match = NA,
        cell_line_evaluable = FALSE,
        pert_type_match = FALSE,
        all_metadata_match = FALSE
      ))
    }
  }

  # Cases where there are truth rows available
  truth_subset$norm_pert_type <- sapply(truth_subset$pert_type, normalise_pert_type)


  if (nrow(predictions) == 0) {
    # Case where no predictions and ground truth states "no groups" = correct
    if (all(truth_subset$controlSamples == "no groups found")) {
      return(data.frame(
        accession_id = accession_id,
        model = model_name,
        pred_index = "no prediction",
        truth_index = "no truth group",
        best_case_overlap = 1,
        best_control_overlap = 1,
        total_sample_overlap = 1,
        gene_match = TRUE,
        normalised_gene_match = TRUE,
        cell_line_match = TRUE,
        normalised_cell_line_match = NA,
        cell_line_evaluable = FALSE,
        pert_type_match = TRUE,
        all_metadata_match = TRUE,
        stringsAsFactors = FALSE
      ))
      # Case where no predictions and ground truth has groups = incorrect (false negative)
    } else {
      return(data.frame(
        accession_id = accession_id,
        model = model_name,
        pred_index = "no prediction",
        truth_index = as.character(rownames(truth_subset)),
        best_case_overlap = 0,
        best_control_overlap = 0,
        total_sample_overlap = 0,
        gene_match = FALSE,
        normalised_gene_match = TRUE,
        cell_line_match = FALSE,
        normalised_cell_line_match = NA,
        cell_line_evaluable = FALSE,
        pert_type_match = FALSE,
        all_metadata_match = FALSE,
        stringsAsFactors = FALSE
      ))
    }
  }

  # Case where there are groups in both ground truth and predictions - check if they match
  results <- list()

  # Identify the best matching group truth row for each prediction
  for (i in 1:nrow(predictions)) {
    pred_row <- predictions[i, ]

    scored_candidates <- data.frame()
    for (j in 1:nrow(truth_subset)) {
      truth_row <- truth_subset[j, ]
      overlaps <- compare_rows(pred_row, truth_row)
      total_score <- mean(c(overlaps$control_overlap, overlaps$case_overlap), na.rm = TRUE)

      scored_candidates <- rbind(scored_candidates, data.frame(
        truth_index = rownames(truth_subset)[j],
        control_overlap = overlaps$control_overlap,
        case_overlap = overlaps$case_overlap,
        total_score = total_score,
        stringsAsFactors = FALSE
      ))
    }

    best_idx <- which.max(scored_candidates$total_score)
    best_candidate <- truth_subset[as.integer(best_idx), ]
    overlap_scores <- scored_candidates[best_idx, ]

    gene_match <- pred_row$perturbed_gene == best_candidate$pert_symbol
    normalised_gene_match <- pred_row$normalized_gene == best_candidate$pert_symbol
    cell_line_match <- pred_row$cell_line == best_candidate$cell_line
    normalised_cell_line_match <- cellline_normalised_match(pred_row, best_candidate)
    pert_type_match <- normalise_pert_type(pred_row$pert_type) == best_candidate$norm_pert_type

    results[[i]] <- data.frame(
      pred_index = as.character(i),
      truth_index = rownames(best_candidate),
      best_case_overlap = overlap_scores$case_overlap,
      best_control_overlap = overlap_scores$control_overlap,
      total_sample_overlap = overlap_scores$total_score,
      accession_id = accession_id,
      gene_match = gene_match,
      normalised_gene_match = normalised_gene_match,
      cell_line_match = cell_line_match,
      normalised_cell_line_match = normalised_cell_line_match,
      cell_line_evaluable = cellline_evaluable(best_candidate),
      cell_line_gt_efo_id = if (is.null(best_candidate$cell_line_gt_efo_id)) NA_character_
                            else as.character(best_candidate$cell_line_gt_efo_id),
      cell_line_gt_efo_label = if (is.null(best_candidate$cell_line_gt_efo_label)) NA_character_
                               else as.character(best_candidate$cell_line_gt_efo_label),
      pert_type_match = pert_type_match,
      all_metadata_match = all(c(gene_match, cell_line_match, pert_type_match)),
      stringsAsFactors = FALSE
    )
  }

  final_df <- cbind(predictions, do.call(rbind, results))
  final_df$model <- model_name
  final_df$cell_line <- as.character(final_df$cell_line)

  return(final_df)
}



# Make outout dir
dir.create(args$outdir)

truth <- read.delim(args$truth)

# Without this column no row is evaluable, so the normalised cell-line metric
# reports zero out of zero rather than erroring.
if (!"cell_line_gt_efo_id" %in% colnames(truth)) {
  message("Ground truth has no cell_line_gt_efo_id column - ",
          "skipping the normalised cell-line metric.")
}

if ("validation" %in% colnames(truth)) {

  truth <- truth[ truth$validation == TRUE ,]

}

prediction_folders <- str_split(args$prediction_folders, ",\\s*")[[1]]

# Anchor on the normalized_ prefix: the cell-line stage drops a
# cellline_normalization_log.tsv into each output folder, which an unanchored
# ".tsv" glob picks up and scores as if it were a model.
files <- lapply(prediction_folders, function(x) list.files(path = x, pattern="^normalized_.*\\.tsv$", full.names = TRUE)) %>% unlist()

results <- lapply(files, evaluate_predictions, truth)


results <-  bind_rows(results)
results$correct <- results$total_sample_overlap==1

truth_groups_total <- nrow(truth[ truth$controlSamples != "no group",])


metrics_summary <- results %>%
  group_by(model) %>%
  summarise(
    # Precision: correct / predicted
    total_group_predictions = sum(pred_index != "no prediction"),
    correct_group_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction"),
    precision_group = correct_group_predictions / total_group_predictions,

    # Recall: correct / true groups
    total_known_groups = nrow(truth[ truth$controlSamples != "no group",]),
    correct_for_recall = sum(total_sample_overlap == 1 & truth_index != "no truth group"),
    recall_known_groups = correct_for_recall / total_known_groups,

    correct_gene_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction" & gene_match),
    correct_normalised_gene_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction" & normalised_gene_match),
    correct_cellline_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction" & cell_line_match),

    # Ontology-normalised cell line. Scored only over rows where the ground
    # truth resolved to a term, so the denominator differs from the raw
    # cell_line_match column above - report it with its own total.
    evaluable_cellline_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction" & cell_line_evaluable, na.rm = TRUE),
    correct_normalised_cellline_predictions = sum(total_sample_overlap == 1 & pred_index != "no prediction" & cell_line_evaluable & normalised_cell_line_match, na.rm = TRUE),

    correct_perturb = sum(total_sample_overlap == 1 & pred_index != "no prediction" & pert_type_match),
    all_match = sum(total_sample_overlap == 1 & pred_index != "no prediction" & all_metadata_match)

  )

metrics_summary$F1 <- (2 * metrics_summary$precision_group * metrics_summary$recall_known_groups)/
  (metrics_summary$precision_group + metrics_summary$recall_known_groups)

metrics_summary$normalised_cellline_accuracy <-
  metrics_summary$correct_normalised_cellline_predictions /
  metrics_summary$evaluable_cellline_predictions



# Clean model names
metrics_summary <- metrics_summary %>%
  mutate(model_clean = model %>%
           str_remove("\\.tsv$") %>%
           str_remove("_keeptitle") %>%
           str_replace_all("_r\\d+.*$", "_finetuned")
  )


# Reshape data and apply reordering *within* each metric
metrics_long <- metrics_summary %>%
  mutate(model_clean = model %>%
           str_remove("\\.tsv$") %>%
           str_remove("_keeptitle") %>%
           str_replace_all("_r\\d+.*$", "_finetuned")
  ) %>%
  pivot_longer(
    cols = c(precision_group, recall_known_groups, F1),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(metric,
                    levels = c("precision_group", "recall_known_groups", "F1"),
                    labels = c("Precision", "Recall", "F1 Score"))
  ) %>%
  # sort 'model_clean' by 'value' for each 'metric'
  mutate(model_ordered = reorder_within(model_clean, value, metric))

# Create an extended color palette
npg_extended <- c(pal_npg()(10), pal_jco()(4))


g <- ggplot(metrics_long, aes(x = model_ordered, y = value, fill = metric)) +
  geom_col() +
  scale_x_reordered() +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +

  scale_fill_npg() +
  facet_wrap(~ metric, ncol = 3, scales = "free_y") +
  coord_flip() +
  labs(
    x = "Model",
    y = "Score"
  ) +
  theme_cowplot(font_size = 16) +
  theme(
    strip.background = element_rect(fill = "lightgrey", color = "black", size = 0.8),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

saveRDS(g, file=sprintf("%s/metrics_plots.RDS",args$outdir))
ggsave(filename = sprintf("%s/metrics.png",args$outdir), plot = g, width = 20, height=8, bg="white")

# Compute incorrect predictions
df <- metrics_summary %>%
  mutate(incorrect_group_predictions = total_group_predictions - correct_group_predictions) %>%
  pivot_longer(cols = c(correct_group_predictions, incorrect_group_predictions),
               names_to = "prediction_type",
               values_to = "count") %>%
  mutate(prediction_type = recode(prediction_type,
                                  correct_group_predictions = "Correct",
                                  incorrect_group_predictions = "Incorrect")) %>%
  mutate(model_clean = model %>%
           str_remove("\\.tsv$") %>%
           str_remove("_keeptitle")
  )

# Order models by performance (precision)
df$model_clean <- factor(df$model_clean, levels = df %>%
                           distinct(model_clean, precision_group) %>%
                           arrange(precision_group) %>%
                           pull(model_clean))

# Make "Correct" appear at the bottom by ordering the factor
df$prediction_type <- factor(df$prediction_type, levels = c("Correct", "Incorrect"))

df$prediction_type <- relevel(df$prediction_type, 'Incorrect')

# Create stacked bar chart
g <- ggplot(df, aes(x = model_clean, y = count, fill = prediction_type)) +
  geom_bar(stat = "identity") +
  labs(x = "Model", y = "Number of Predicted Groups", fill = "Prediction Type") +
  cowplot::theme_cowplot(font_size = 22) +
  ggsci::scale_fill_npg() +
  coord_flip() +
  geom_hline(yintercept=truth_groups_total, linetype='dashed', col = 'black')

saveRDS(g, file = sprintf("%s/group_correct_plot.RDS",args$outdir))

ggsave(sprintf("%s/group_correct_plot.png",args$outdir),g,width = 12,height = 6,bg = "white")


df_details <- metrics_summary %>%
  select(model,
         correct_group_predictions,
         all_match,
         correct_cellline_predictions,
         correct_normalised_cellline_predictions,
         correct_gene_predictions,
         correct_normalised_gene_predictions,
         correct_perturb) %>%
  pivot_longer(
    cols = c(correct_group_predictions,
             all_match,
             correct_cellline_predictions,
             correct_normalised_cellline_predictions,
             correct_gene_predictions,
             correct_normalised_gene_predictions,
             correct_perturb),
    names_to = "category",
    values_to = "count"
  ) %>%
  mutate(category = recode(category,
                           correct_group_predictions = "Group",
                           all_match = "All metadata match",
                           correct_cellline_predictions = "Cell line",
                           correct_normalised_cellline_predictions = "NormalisedCellLine",
                           correct_gene_predictions = "Gene",
                           correct_normalised_gene_predictions = "NormalisedGene",
                           correct_perturb = "Perturbation type"),
         category = factor(category,
                           levels = c("Group",
                                      "All metadata match",
                                      "Cell line",
                                      "NormalisedCellLine",
                                      "Gene",
                                      "NormalisedGene",
                                      "Perturbation type")),
         # Same cleaning as metrics_summary: the untrimmed finetuned model names
         # are long enough to squeeze the faceted panels down to nothing.
         model_clean = model %>%
           str_remove("\\.tsv$") %>%
           str_remove("training_huggingface_\\._") %>%
           str_remove("_keeptitle") %>%
           str_replace_all("_r\\d+.*$", "_finetuned")
  )


# Drop "Group" category and drop the unused factor level
df_details_nogroup <- df_details %>%
  filter(category != "Group") %>%
  mutate(category = fct_drop(category))

# Get the Group values as reference
df_group_ref <- df_details %>%
  filter(category == "Group") %>%
  select(model_clean, correct_group_predictions = count)

# Plot
g <- ggplot(df_details_nogroup, aes(x = model_clean, y = count, fill = category)) +
  geom_bar(stat = "identity") +
  geom_segment(data = df_group_ref,
               aes(x = as.numeric(factor(model_clean)) - 0.4,
                   xend = as.numeric(factor(model_clean)) + 0.4,
                   y = correct_group_predictions,
                   yend = correct_group_predictions),
               linetype = "longdash", color = "black", linewidth = 2,
               inherit.aes = FALSE) +
  labs(x = "Model",
       y = "Number of Predictions",
       fill = "Within Correct Group:") +
  cowplot::theme_cowplot(font_size = 22) +
  ggsci::scale_fill_npg() +
  coord_flip() +
  # Shared scales: with free scales every panel redraws the full model axis,
  # which leaves almost no width for the bars once there are several models.
  facet_wrap(~category) +
  theme(legend.position = "none") +
  theme(
    strip.background = element_rect(fill = "lightgrey", color = "black", size = 0.8),
  )

saveRDS(g, file=sprintf("%s/correctgroup_metrics.RDS",args$outdir))
ggsave(sprintf("%s/correctgroup_metrics.png",args$outdir), g, width = 18,height = 10,bg = "white")

write.table(results, file = sprintf("%s/results.txt",args$outdir), quote = FALSE, row.names = FALSE, col.names = TRUE, sep="\t")
write.table(metrics_summary, file =  sprintf("%s/metrics_summary.txt",args$outdir), quote = FALSE, row.names = FALSE, col.names = TRUE, sep="\t")
