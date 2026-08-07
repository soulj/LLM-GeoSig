#!/usr/bin/env Rscript

library(argparse)
library(edgeR)
library(limma)
library(sva)

parser <- ArgumentParser(description = "Differential expression pipeline from LLM output")


parser$add_argument("--sig_id", required = TRUE)
parser$add_argument("--metadata", required = TRUE)
parser$add_argument("--counts_dir", required = TRUE)
parser$add_argument("--out_dir", required = TRUE)

args <- parser$parse_args()


# Helper functions
parseSampleList <- function(x) {
  if (is.na(x) || x == "") return(character(0))
  trimws(unlist(strsplit(x, ",")))
}

regressSVs <- function(y, mod, svaobj, P = ncol(mod)) {
  X <- cbind(mod, svaobj$sv)
  Hat <- solve(t(X) %*% X) %*% t(X)
  beta <- Hat %*% t(y)
  y - t(as.matrix(X[, -c(1:P)]) %*% beta[-c(1:P), ])
}


chdirSig <- function(data, sampleclass, gammas = list(1), nnull = 10) {

  mat <- as.matrix(data[, -1])
  rownames(mat) <- data[[1]]

  mean_class1 <- rowMeans(mat[, sampleclass == 1, drop = FALSE])
  mean_class2 <- rowMeans(mat[, sampleclass == 2, drop = FALSE])
  meanvec <- mean_class2 - mean_class1

  pca1 <- prcomp(t(mat))

  n1 <- sum(sampleclass == 1)
  n2 <- sum(sampleclass == 2)

  cumsum <- pca1$sdev^2 / sum(pca1$sdev^2)
  keepPC <- max(2, length(cumsum[cumsum > 0.001]))

  V <- pca1$rotation[, seq_len(keepPC)]
  R <- pca1$x[, seq_len(keepPC), drop = FALSE]

  Dd <- (t(R[sampleclass == 1, ]) %*% R[sampleclass == 1, ] +
           t(R[sampleclass == 2, ]) %*% R[sampleclass == 2, ]) /
    (n1 + n2 - 2)

  sigma <- mean(diag(Dd))

  ShrunkMats <- lapply(gammas, function(x)
    solve(x * Dd + sigma * (1 - x) * diag(keepPC)))

  b <- lapply(ShrunkMats, function(x)
    matrix(
      V %*% x %*% t(V) %*% meanvec,
      dimnames = list(as.character(data[[1]]), NULL)
    )
  )

  b <- lapply(b, function(x) x / sqrt(sum(x^2)))

  return(b)
}

run_chdir <- function(v, condition, svobj = NULL, design = NULL) {

  expr <- v$E

  if (!is.null(svobj) && svobj$n.sv > 0) {
    expr <- regressSVs(expr, design, svobj)
  }

  df <- data.frame(gene = rownames(expr), expr, check.names = FALSE)
  sampleclass <- ifelse(condition == "control", 1, 2)

  cd <- chdirSig(df, sampleclass)

  data.frame(
    gene = rownames(cd[[1]]),
    chdir = as.numeric(cd[[1]][,1])
  )
}


run_voom_limma <- function(counts, condition, covariates = NULL) {
  dge <- DGEList(counts)
  dge <- calcNormFactors(dge)
  condition <- factor(condition, levels = c("control", "case"))

  if (is.null(covariates)) {
    design <- model.matrix(~ condition)
  } else {
    design <- model.matrix(~ condition + ., data = covariates)
  }

  v <- voom(dge, design, plot = FALSE)
  fit <- eBayes(lmFit(v, design))
  tt <- topTable(fit, coef = "conditioncase", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt
}


run_svaseq_safe <- function(counts, mod, mod0, sig_id) {

  n_est <- tryCatch(num.sv(counts, mod), error = function(e) 0)

  if (n_est <= 0) return(NULL)

  for (k in seq(n_est, 1, by = -1)) {
    sv_try <- tryCatch(
      svaseq(counts, mod, mod0, n.sv = k),
      error = function(e) NULL
    )
    if (!is.null(sv_try)) return(sv_try)
  }

  return(NULL)
}


meta <- read.delim(args$meta, stringsAsFactors = FALSE, check.names = FALSE)
meta <- meta[meta$sig_id == args$sig_id, , drop = FALSE]

if (nrow(meta) == 0) stop("No matching sig_id found")

row <- meta[1, ]
sig_id <- row$sig_id

# Output dirs
sub_dirs <- c("limma_fc","limma_padj","limma_sva_fc","limma_sva_padj","chrdir","chrdir_sva")
full_paths <- file.path(args$out_dir, sub_dirs)
names(full_paths) <- sub_dirs
sapply(c(args$out_dir, full_paths), dir.create, showWarnings = FALSE, recursive = TRUE)

message("Processing: ", sig_id)

# Load counts
counts_pattern <- file.path(args$counts_dir, paste0(meta$accession, "_raw_counts"))
files <- Sys.glob(paste0(counts_pattern, "*.tsv*"))

if (length(files) == 0) stop("No counts file found")

ct <- read.delim(files[1], check.names = FALSE)
counts <- as.matrix(ct[, -1])
rownames(counts) <- ct[[1]]

ctrl <- parseSampleList(row$control_samples)
case <- parseSampleList(row$case_samples)

samples_present <- intersect(c(ctrl, case), colnames(counts))
ctrl_present <- intersect(ctrl, samples_present)
case_present <- intersect(case, samples_present)

if (length(ctrl_present) < 2 || length(case_present) < 2) {
  message("Warning: Insufficient samples for ", sig_id, ". Exiting")
  quit(status = 0)
}

# Check that there aren't overlapping samples
overlapping_samples <- intersect(ctrl_present, case_present)

if (length(overlapping_samples) > 0) {
  message("Error: Invalid design. The following sample(s) appear in both case and control: ",
          paste(overlapping_samples, collapse = ", "))
  quit(status = 0)
}

counts <- counts[, samples_present, drop = FALSE]
condition <- ifelse(samples_present %in% ctrl_present, "control", "case")

counts <- counts[rowSums(counts) > 0, ]

# limma
res <- run_voom_limma(counts, condition)

write.table(res[,c("gene","logFC")],
            file.path(full_paths["limma_fc"], paste0(row$sig_id, ".txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

write.table(res[,c("gene","adj.P.Val")],
            file.path(full_paths["limma_padj"], paste0(row$sig_id, ".txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

# voom object for chdir
dge <- calcNormFactors(DGEList(counts))
design <- model.matrix(~ factor(condition, levels=c("control","case")))
v <- voom(dge, design, plot=FALSE)

cd <- run_chdir(v, condition)
write.table(cd,
            file.path(full_paths["chrdir"], paste0(row$sig_id, "_chdir.txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

# SVA
mod  <- model.matrix(~ condition)
mod0 <- model.matrix(~ 1, data = data.frame(condition = condition))  # fix: supply data

svobj <- run_svaseq_safe(counts, mod, mod0, sig_id)

if (!is.null(svobj) && svobj$n.sv > 0) {

  svdf <- as.data.frame(svobj$sv)
  colnames(svdf) <- paste0("SV", seq_len(ncol(svdf)))

  resb <- run_voom_limma(counts, condition, svdf)

  write.table(resb[, c("gene", "logFC")],
              file.path(full_paths["limma_sva_fc"], paste0(row$sig_id, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  write.table(resb[, c("gene", "adj.P.Val")],
              file.path(full_paths["limma_sva_padj"], paste0(row$sig_id, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  design_sva <- model.matrix(
    ~ factor(condition, levels = c("control", "case")) + .,
    data = svdf
  )

  v_sva <- voom(dge, design_sva, plot = FALSE)

  cd_b <- run_chdir(v_sva, condition, svobj, design)
  write.table(cd_b,
              file.path(full_paths["chrdir_sva"], paste0(row$sig_id, "_chdir_batch.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
