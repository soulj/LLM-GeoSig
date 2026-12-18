## colData columns computed from a build's written assays
##
## Sourced by make-data.R after utils.R. Every function reads the assays back
## from the HDF5 resource, so the columns describe the values as hosted
## (float32 for all assays but padj), not the values before they were written.


#' Split column indices into blocks
#'
#' @noRd
column_blocks <- function(n, size = 500L) {
  split(seq_len(n), ceiling(seq_len(n) / size))
}


## Signature strength ---------------------------------------------------------

#' Differentially expressed genes per signature, for a limma build
#'
#' After LINCS L1000's distil_ss, which counts landmark genes with |z| >= 2:
#' here, genes with limma adjusted p < 0.05, and of those the genes changed at
#' least 2-fold. Strength depends on replicates, depth and platform, so it is
#' only comparable within an atlas.
#'
#' @param h5 Path to the HDF5 file of a limma or limma_sva build.
#' @param n_genes_measured Genes measured by each signature, in column order.
#'
#' @return A data frame with n_de_genes, n_de_genes_2fold and pct_de_genes,
#'   one row per signature in column order.
#'
#' @noRd
signature_strength <- function(h5, n_genes_measured) {
  padj <- HDF5Array::HDF5Array(h5, "padj")
  lfc <- HDF5Array::HDF5Array(h5, "log2fc")

  counts <- lapply(column_blocks(ncol(padj)), function(i) {
    p <- as.matrix(padj[, i])
    l <- as.matrix(lfc[, i])
    sig <- !is.na(p) & p < 0.05
    cbind(colSums(sig), colSums(sig & abs(l) >= 1))
  })
  counts <- do.call(rbind, counts)

  data.frame(
    n_de_genes = as.integer(counts[, 1]),
    n_de_genes_2fold = as.integer(counts[, 2]),
    pct_de_genes = round(100 * (counts[, 1] / n_genes_measured), 2)
  )
}


## Reproducibility (self-connectivity) ----------------------------------------

#' Cell line key: the EFO or BTO ID, or the normalised name where none was
#' assigned
#'
#' @noRd
cell_line_key <- function(cd) {
  name <- gsub("[^a-z0-9]", "", tolower(cd$cell_line))
  ifelse(
    is.na(cd$cell_line_efo_id) | cd$cell_line_efo_id == "",
    paste0("name:", name),
    cd$cell_line_efo_id
  )
}


#' Which signatures share any sample
#'
#' @return A logical signatures x signatures matrix.
#'
#' @noRd
shared_samples <- function(cd) {
  samples <- strsplit(paste(cd$control_samples, cd$case_samples, sep = ","), ",")
  gsm <- unique(unlist(samples))
  m <- Matrix::sparseMatrix(
    i = rep(seq_along(samples), lengths(samples)),
    j = match(unlist(samples), gsm),
    x = 1,
    dims = c(length(samples), length(gsm))
  )
  as.matrix(Matrix::tcrossprod(m) > 0)
}


#' Spearman similarity of every pair of signatures in a build
#'
#' Over the genes measured in at least half the build's signatures, computed
#' as the cosine of centred ranks with unmeasured genes at 0. Each signature's
#' own target gene is set to 0, so a target's knockdown never adds to a
#' similarity.
#'
#' @param h5 Path to the build's HDF5 file.
#' @param assay_name The assay to compare signatures on.
#' @param entrez Target gene Entrez ID of each signature.
#' @param gene_ids Row identifiers of the assay.
#'
#' @return A signatures x signatures matrix.
#'
#' @noRd
signature_similarity <- function(h5, assay_name, entrez, gene_ids) {
  a <- HDF5Array::HDF5Array(h5, assay_name)
  blocks <- column_blocks(ncol(a))

  measured <- Reduce(`+`, lapply(blocks, function(i) {
    rowSums(!is.na(as.matrix(a[, i])))
  }))
  keep <- measured >= ncol(a) / 2
  target_row <- match(as.character(entrez), gene_ids[keep])

  x <- do.call(cbind, lapply(blocks, function(i) {
    apply(as.matrix(a[keep, i]), 2, function(v) {
      r <- rank(v, na.last = "keep")
      r <- r - mean(r, na.rm = TRUE)
      r[is.na(r)] <- 0
      r
    })
  }))

  has <- !is.na(target_row)
  x[cbind(target_row[has], which(has))] <- 0
  x <- sweep(x, 2, sqrt(colSums(x^2)), "/")

  crossprod(x)
}


#' Percentile of x among bg, ties counting half
#'
#' @noRd
pct_of <- function(x, bg) {
  (sum(bg < x) + 0.5 * sum(bg == x)) / length(bg)
}


#' Same-gene agreement across studies, after LINCS L1000 self-connectivity
#'
#' A sibling of signature q is another signature of the build that perturbs
#' the same gene in the same direction (KD and KO together as loss of
#' function, OE as gain), from a different GEO series and a different cell
#' line, sharing no sample with q. For q and a sibling s, the score is the
#' percentile of sim(q, s) among sim(q, b) for background signatures b of
#' other genes, none from q's series or sharing a sample with q, taken from
#' s's cell line (10 or more) or from s's own series (5 or more). A
#' signature's score is the median over its siblings, as a percentile: 50 is
#' no more similar than other genes.
#'
#' @param h5 Path to the build's HDF5 file.
#' @param assay_name The assay to compare signatures on.
#' @param cd The build's colData, as a data frame.
#' @param gene_ids Row identifiers of the assay.
#'
#' @return A data frame with reproducibility_percentile,
#'   reproducibility_percentile_within_study and n_other_studies, one row per
#'   signature in column order.
#'
#' @noRd
self_connectivity <- function(
  h5,
  assay_name,
  cd,
  gene_ids,
  min_cell_line_bg = 10L,
  min_series_bg = 5L
) {
  s_mat <- signature_similarity(h5, assay_name, cd$entrez_gene_id, gene_ids)
  shared <- shared_samples(cd)

  gene <- as.character(cd$entrez_gene_id)
  direction <- ifelse(cd$pert_type == "OE", "gain", "loss")
  acc <- cd$accession
  cl <- cell_line_key(cd)
  n <- nrow(cd)
  idx <- seq_len(n)
  series_of <- function(x) sub("_.*", "", x)

  out <- data.frame(
    reproducibility_percentile = rep(NA_real_, n),
    reproducibility_percentile_within_study = NA_real_,
    n_other_studies = 0L
  )

  for (q in idx) {
    if (is.na(gene[[q]])) {
      next
    }

    usable <- acc != acc[[q]] & !shared[q, ]
    other_gene <- usable & (is.na(gene) | gene != gene[[q]])
    sibs <- which(
      usable & gene %in% gene[[q]] & direction == direction[[q]] & cl != cl[[q]]
    )
    if (!length(sibs)) {
      next
    }

    pct_cl <- pct_se <- rep(NA_real_, length(sibs))
    for (k in seq_along(sibs)) {
      s <- sibs[[k]]
      bg_cl <- s_mat[q, other_gene & cl == cl[[s]] & idx != s]
      bg_se <- s_mat[q, other_gene & acc == acc[[s]] & idx != s]
      if (length(bg_cl) >= min_cell_line_bg) {
        pct_cl[[k]] <- pct_of(s_mat[q, s], bg_cl)
      }
      if (length(bg_se) >= min_series_bg) {
        pct_se[[k]] <- pct_of(s_mat[q, s], bg_se)
      }
    }

    scored <- !is.na(pct_cl)
    out$n_other_studies[[q]] <- length(unique(series_of(cd$sig_id[sibs[scored]])))
    if (any(scored)) {
      out$reproducibility_percentile[[q]] <- round(100 * median(pct_cl[scored]), 1)
    }
    if (any(!is.na(pct_se))) {
      out$reproducibility_percentile_within_study[[q]] <-
        round(100 * median(pct_se, na.rm = TRUE), 1)
    }
  }

  out
}


## Confidence label -----------------------------------------------------------

confidence_levels <- c("models_agree", "one_model_uncontested", "contested", "curated")
confidence_cutoff <- 90
min_paralog_identity <- 50


#' Paralogs of each gene, by Entrez ID
#'
#' @param paralog_file Ensembl BioMart export of human paralogues (gene, name,
#'   paralogue gene, paralogue name, the two percent identities, last common
#'   ancestor).
#' @param gene_ids Entrez IDs of the NCBI gene annotation.
#' @param ensembl_ids The matching Ensembl gene IDs (EnsemblGeneID).
#'
#' @return A list of paralog Entrez IDs, named by Entrez ID.
#'
#' @noRd
read_paralogs <- function(paralog_file, gene_ids, ensembl_ids) {
  ens2entrez <- stats::setNames(gene_ids, ensembl_ids)

  p <- read_tsv_file(paralog_file)
  names(p) <- c("ens", "symbol", "par_ens", "par_symbol", "id", "id_r1", "subtype")

  identity <- pmax(as.numeric(p$id), as.numeric(p$id_r1), na.rm = TRUE)
  p <- p[
    !is.na(p$par_ens) & p$par_ens != "" &
      !is.na(identity) & identity >= min_paralog_identity,
  ]

  entrez <- unname(ens2entrez[p$ens])
  par_entrez <- unname(ens2entrez[p$par_ens])
  ok <- !is.na(entrez) & !is.na(par_entrez) & entrez != par_entrez
  pairs <- unique(data.frame(entrez = entrez[ok], par_entrez = par_entrez[ok]))

  split(pairs$par_entrez, pairs$entrez)
}


#' Signed target percentile and paralog gap of one signature
#'
#' The percentile of the target gene with the signature signed so that 100 is
#' the strongest change in the expected direction (down for KD and KO, up for
#' OE), and its gap to the best paralog with 50% or more identity.
#'
#' @noRd
target_metrics <- function(v, entrez, direction, paralogs_of) {
  out <- c(target_pct = NA_real_, paralog_gap = NA_real_)
  v <- v[!is.na(v)]
  if (is.na(entrez) || is.na(direction) || !entrez %in% names(v)) {
    return(out)
  }

  signed <- rank(direction * v) / length(v) * 100
  out[["target_pct"]] <- signed[[entrez]]

  par <- intersect(paralogs_of[[entrez]], names(v))
  if (length(par)) {
    out[["paralog_gap"]] <- signed[[entrez]] - max(signed[par])
  }

  out
}


#' Confidence label of every signature of an atlas
#'
#' Computed on the atlas's chrdir build, and given to all four of its builds:
#'   models_agree           both models give the same samples and gene, or the
#'                          same samples and the atlas's gene has a signed
#'                          target percentile >= 90
#'   one_model_uncontested  one model, no paralog above the gene, and the other
#'                          model predicted no groups in the series
#'   contested              the rest: genes differ and the target ranks lower
#'                          or is not measured, a paralog ranks above the gene,
#'                          or the other model grouped the series differently
#'   curated                curated rows (training, validation and test series)
#'
#' @param h5 Path to the HDF5 file of the atlas's chrdir build.
#' @param cd The chrdir build's colData, as a data frame.
#' @param gene_ids Row identifiers of the assay.
#' @param paralogs_of Output of \code{read_paralogs()}.
#' @param series_models Data frame of the (accession, model) pairs in which a
#'   model predicted one or more groups.
#'
#' @return A data frame with sig_id, confidence, paralog_above and
#'   target_pct_signed.
#'
#' @noRd
confidence_label <- function(h5, cd, gene_ids, paralogs_of, series_models) {
  stopifnot(!anyNA(cd$gene_disagrees), !anyNA(cd$model))

  a <- HDF5Array::HDF5Array(h5, "chrdir")
  stopifnot(nrow(a) == length(gene_ids), ncol(a) == nrow(cd))

  llm <- which(cd$model != "curated")
  direction <- ifelse(cd$pert_type == "OE", 1, -1)
  m <- matrix(
    NA_real_,
    nrow(cd),
    2,
    dimnames = list(NULL, c("target_pct", "paralog_gap"))
  )

  for (block in split(llm, ceiling(seq_along(llm) / 500))) {
    x <- as.matrix(a[, block, drop = FALSE])
    rownames(x) <- gene_ids
    for (k in seq_along(block)) {
      i <- block[[k]]
      m[i, ] <- target_metrics(
        x[, k],
        as.character(cd$entrez_gene_id[[i]]),
        direction[[i]],
        paralogs_of
      )
    }
  }

  found <- paste(series_models$accession, series_models$model)
  one <- cd$model %in% c("Magistral", "Qwen3-finetuned")
  both <- cd$model == "Qwen3-finetuned, Magistral"
  stopifnot(
    all(one | both | cd$model == "curated"),
    all(paste(cd$accession, cd$model)[one] %in% found)
  )
  other <- ifelse(cd$model == "Magistral", "Qwen3-finetuned", "Magistral")
  other_found <- paste(cd$accession, other) %in% found

  target_pct <- m[, "target_pct"]
  paralog_gap <- m[, "paralog_gap"]
  target_high <- !is.na(target_pct) & target_pct >= confidence_cutoff
  paralog_above <- !is.na(paralog_gap) & paralog_gap < 0

  label <- ifelse(
    cd$model == "curated", "curated",
    ifelse(both & !cd$gene_disagrees, "models_agree",
    ifelse(both & cd$gene_disagrees & target_high, "models_agree",
    ifelse(both, "contested",
    ifelse(paralog_above, "contested",
    ifelse(!other_found, "one_model_uncontested", "contested"))))))

  data.frame(
    sig_id = cd$sig_id,
    confidence = factor(label, confidence_levels),
    paralog_above = ifelse(cd$model == "curated", NA, paralog_gap < 0),
    target_pct_signed = target_pct
  )
}


## Annotation from the input tables -------------------------------------------

## The set each group came from. Curated groups keep their split; groups
## predicted by the models are named by the source of their series.

set_labels <- c(
  training = "training",
  validation = "validation",
  test = "test",
  postsep2025 = "test_after_sep2025",
  geo_rnaseq = "predicted_geo_rnaseq",
  archs4_rnaseq = "predicted_archs4_rnaseq",
  geo_array = "predicted_array"
)


#' Readable set names
#'
#' @noRd
relabel_set <- function(set) {
  unknown <- setdiff(unique(set), names(set_labels))
  if (length(unknown)) {
    stop("Unknown set value(s): ", paste(unknown, collapse = ", "))
  }
  unname(set_labels[set])
}


#' Array maker and chip of each series, from the pipeline's <GSE>_array.json
#'
#' @param accession GEO series accessions.
#' @param json_dir Folder holding the <GSE>_array.json files.
#'
#' @return A data frame with maker and chip, one row per accession.
#'
#' @noRd
array_info <- function(accession, json_dir) {
  first <- function(x) {
    if (is.null(x) || !length(x)) NA_character_ else as.character(x[[1]])
  }

  acc <- unique(accession)
  info <- lapply(acc, function(a) {
    f <- file.path(json_dir, paste0(a, "_array.json"))
    if (!file.exists(f)) {
      return(c(maker = NA_character_, chip = NA_character_))
    }
    j <- jsonlite::read_json(f)
    c(maker = first(j$maker), chip = first(j$chip))
  })
  info <- do.call(rbind, info)

  i <- match(accession, acc)
  data.frame(maker = info[i, "maker"], chip = info[i, "chip"])
}
