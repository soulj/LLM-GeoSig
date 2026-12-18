#!/usr/bin/env Rscript

## Build one atlas of perturbMatch v2
##
## There are three atlases (GEO RNA-seq, ARCHS4 RNA-seq and GEO microarray),
## each built with four methods (chrdir, chrdir_sva, limma and limma_sva):
## twelve builds, each an HDF5 file of assays and a colData file, plus one gene
## annotation shared by all twelve. This script writes the four builds of one
## atlas, so run it once per atlas into the same output folder. It stops if the
## gene annotation differs from one already there. The pipeline's ATLAS entry
## runs it (modules/atlas.nf).
##
## Usage:
##   Rscript make-data.R atlas=<atlas> signature_metadata=<file> \
##     gene_annotation=<file> signatures=<dir> signature_qc=<file> \
##     paralogs=<file> series_models=<file> [array_json=<dir>]
##     [provenance=<file>] out=<dir>
##
## atlas               geo_rnaseq, archs4_rnaseq or geo_array.
## signature_metadata  One row per case/control group, sig_id first, shared by
##                     the three atlases so a sig_id is the same group in each
##                     (the pipeline's atlas input table).
## gene_annotation     NCBI gene annotation of GRCh38.p13
##                     (Human.GRCh38.p13.annot.tsv), the rows of every build.
## signatures          The atlas's signature folder from the pipeline, holding
##                     chrdir, chrdir_sva, limma_fc, limma_padj, limma_sva_fc
##                     and limma_sva_padj, one file per signature named by its
##                     sig_id.
## signature_qc        The pipeline's per-signature QC (qc/<sig_id>_qc.txt from
##                     CALCULATE_SIGNATURE) for all sources, one row each, with
##                     a source column; gives replicate_agreement.
## paralogs            Ensembl BioMart export of human paralogues, for the
##                     confidence label.
## series_models       The (accession, model) pairs in which each model
##                     predicted one or more groups, for the confidence label.
## array_json          geo_array only: the folder of the pipeline's
##                     <GSE>_array.json files, for maker and chip.
## provenance          Optional two-column TSV (key, value): the pipeline commit,
##                     build date and input checksums, copied into the metadata
##                     of every build.
## out                 Output folder.
##
## colData columns, after the signature_metadata columns:
##   maker, chip (geo_array only, after technology)
##   target_gene_percentile   percentile of the target gene in the first assay
##   n_genes_measured         genes of the annotation the signature measures
##   n_de_genes, n_de_genes_2fold, pct_de_genes (limma builds)
##   reproducibility_percentile, reproducibility_percentile_within_study,
##     n_other_studies        same-gene agreement across studies
##   replicate_agreement      75th percentile of correlations between disjoint
##                            sample pairs (pipeline QC cc_q75)
##   confidence, paralog_above, target_pct_signed  from the chrdir build
## See coldata.R for how each is computed.

script_path <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(sub("^--file=", "", script_path))

source(file.path(script_dir, "utils.R"))
source(file.path(script_dir, "coldata.R"))

suppressMessages(library(SummarizedExperiment))

## Arguments

args <- commandArgs(trailingOnly = TRUE)
args <- stats::setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
required <- c(
  "atlas", "signature_metadata", "gene_annotation", "signatures",
  "signature_qc", "paralogs", "series_models", "out"
)
missing_args <- setdiff(required, names(args))
if (length(missing_args)) {
  stop("Missing argument(s): ", paste(missing_args, collapse = ", "))
}

atlas <- args[["atlas"]]
stopifnot(atlas %in% names(atlas_metadata))
if (atlas == "geo_array" && !"array_json" %in% names(args)) {
  stop("geo_array needs array_json=<dir>")
}

output_dir <- args[["out"]]

provenance <- list()
if ("provenance" %in% names(args)) {
  p <- utils::read.delim(args[["provenance"]], header = FALSE, colClasses = "character",
                         col.names = c("key", "value"))
  provenance <- list(provenance = stats::setNames(as.list(p$value), p$key))
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## Gene annotation, the rows of every build

gene_metadata <- read_tsv_file(args[["gene_annotation"]])
gene_metadata <- gene_metadata[!duplicated(gene_metadata$GeneID), ]
gene_ids <- as.character(gene_metadata$GeneID)
stopifnot(!anyNA(gene_ids), all(grepl("^[0-9]+$", gene_ids)))

# Empty annotation as NA, whole-number columns as double
gene_metadata[] <- lapply(gene_metadata, function(x) {
  if (is.character(x)) x[x == ""] <- NA_character_
  if (is.integer(x)) x <- as.numeric(x)
  x
})
rownames(gene_metadata) <- gene_ids
gene_metadata <- S4Vectors::DataFrame(gene_metadata)

## Signature metadata

signature_metadata <- read_tsv_file(args[["signature_metadata"]])
stopifnot(
  names(signature_metadata)[[1]] == "sig_id",
  !anyDuplicated(signature_metadata$sig_id)
)

min_genes <- atlas_metadata[[atlas]]$min_genes

## Assays
##
## Each build's assays are written, and only its colData kept in memory, so
## one build's matrices are held at a time.

build_one <- function(method) {
  dirs <- file.path(args[["signatures"]], method_metadata[[method]]$dirs)
  names(dirs) <- names(method_metadata[[method]]$dirs)

  if ("chrdir" %in% names(dirs)) {
    res <- build_assay(dirs[["chrdir"]], "chdir", signature_metadata, gene_ids, min_genes)
    assays <- list(chrdir = res$assay)
    coldata <- res$coldata
  } else {
    res_fc <- build_assay(dirs[["log2fc"]], "logFC", signature_metadata, gene_ids, min_genes)
    # padj only for the signatures that passed min_genes on log2fc
    res_fdr <- build_assay(
      dirs[["padj"]],
      "adj.P.Val",
      signature_metadata[
        signature_metadata$sig_id %in% colnames(res_fc$assay),
        ,
        drop = FALSE
      ],
      gene_ids,
      min_genes = 0L
    )
    stopifnot(identical(colnames(res_fc$assay), colnames(res_fdr$assay)))

    # Floor padj so exact zeros do not give an infinite pi; NA padj (low expression) stays NA in pi
    padj_safe <- pmax(res_fdr$assay, .Machine$double.eps)
    assays <- list(
      log2fc = res_fc$assay,
      padj = res_fdr$assay,
      pi = res_fc$assay * (-log10(padj_safe))
    )
    coldata <- res_fc$coldata
  }

  se <- SummarizedExperiment(
    assays = assays,
    rowData = gene_metadata,
    colData = S4Vectors::DataFrame(coldata, check.names = FALSE)
  )

  first <- assays[[1]]
  se$target_gene_percentile <- target_gene_percentile(first, as.character(se$entrez_gene_id))
  se$n_genes_measured <- colSums(!is.na(first))

  name <- resource_name(atlas, method)
  write_assays(se, file.path(output_dir, paste0(name, "_assays.h5")))
  message(sprintf("%s: %d signatures by %d genes", name, ncol(se), nrow(se)))

  list(col_data = colData(se), row_data = rowData(se), assay_names = assayNames(se))
}

methods <- names(method_metadata)
built <- lapply(stats::setNames(nm = methods), function(m) {
  b <- build_one(m)
  gc()
  b
})

## Gene annotation resource, shared by all twelve builds

row_data <- built[[1]]$row_data
stopifnot(all(vapply(built, function(b) identical(b$row_data, row_data), logical(1))))

row_data_file <- file.path(output_dir, paste0(row_data_name, ".rds"))
if (!file.exists(row_data_file)) {
  # Written whole and then renamed, as another atlas may be reading it
  tmp <- tempfile(tmpdir = output_dir, fileext = ".rds")
  saveRDS(row_data, tmp)
  file.rename(tmp, row_data_file)
}
if (!identical(readRDS(row_data_file), row_data)) {
  stop(row_data_file, " differs from the gene annotation of this build")
}

## colData

h5_of <- function(method) {
  file.path(output_dir, paste0(resource_name(atlas, method), "_assays.h5"))
}

# Confidence comes from the chrdir build and labels all four builds, so the
# four carry the same label for a signature
confidence <- confidence_label(
  h5_of("chrdir"),
  as.data.frame(built$chrdir$col_data),
  gene_ids,
  read_paralogs(args[["paralogs"]], gene_ids, gene_metadata$EnsemblGeneID),
  read_tsv_file(args[["series_models"]])
)

signature_qc <- read_tsv_file(args[["signature_qc"]])
signature_qc <- signature_qc[signature_qc$source == atlas_metadata[[atlas]]$qc_source, ]

for (method in methods) {
  cd <- built[[method]]$col_data
  h5 <- h5_of(method)

  cd$set <- relabel_set(cd$set)

  if (atlas == "geo_array") {
    info <- array_info(cd$accession, args[["array_json"]])
    cd$maker <- info$maker
    cd$chip <- info$chip
    others <- setdiff(colnames(cd), c("maker", "chip"))
    cd <- cd[, append(others, c("maker", "chip"), after = match("technology", others))]
  }

  if (method %in% c("limma", "limma_sva")) {
    strength <- signature_strength(h5, cd$n_genes_measured)
    for (col in names(strength)) cd[[col]] <- strength[[col]]
  }

  reproducibility <- self_connectivity(
    h5,
    built[[method]]$assay_names[[1]],
    as.data.frame(cd),
    gene_ids
  )
  for (col in names(reproducibility)) cd[[col]] <- reproducibility[[col]]

  i <- match(cd$sig_id, signature_qc$sig_id)
  if (anyNA(i)) {
    stop(sum(is.na(i)), " signature(s) of ", method, " have no pipeline QC row")
  }
  cd$replicate_agreement <- round(signature_qc$cc_q75[i], 3)

  # SVA and limma builds can hold fewer signatures than chrdir, never others
  j <- match(cd$sig_id, confidence$sig_id)
  stopifnot(!anyNA(j))
  cd$confidence <- confidence$confidence[j]
  cd$paralog_above <- confidence$paralog_above[j]
  cd$target_pct_signed <- confidence$target_pct_signed[j]

  name <- resource_name(atlas, method)
  write_coldata(
    cd,
    name,
    output_dir,
    metadata = c(
      method_metadata[[method]][c("method", "batch_correction", "ref_metric", "default_metric")],
      list(atlas = atlas, build_version = build_version, source_doi = source_doi),
      provenance
    ),
    assay_names = built[[method]]$assay_names
  )

  ## Read the assays back before the files are uploaded
  verify_h5(h5, built[[method]]$assay_names)

  message(sprintf(
    "%s: %d signatures, target percentile for %d, reproducibility for %d",
    name, nrow(cd), sum(!is.na(cd$target_gene_percentile)),
    sum(!is.na(cd$reproducibility_percentile))
  ))
}

print(table(confidence = confidence$confidence))
