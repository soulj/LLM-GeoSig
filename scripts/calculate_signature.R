#!/usr/bin/env Rscript

library(argparse)
library(edgeR)
library(limma)
library(sva)

parser <- ArgumentParser(description = "Differential expression pipeline from LLM output")


parser$add_argument("--sig_id", required = TRUE)
parser$add_argument("--metadata", required = TRUE)
parser$add_argument("--counts", required = TRUE)
parser$add_argument("--out_dir", required = TRUE)
parser$add_argument("--data_type", default = "counts", choices = c("counts", "logexpr"))

args <- parser$parse_args()
is_log <- args$data_type == "logexpr"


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


# limma-trend on log expression, or voom then limma on counts
run_limma <- function(expr, condition, covariates = NULL, is_log = FALSE) {
  condition <- factor(condition, levels = c("control", "case"))

  if (is.null(covariates)) {
    design <- model.matrix(~ condition)
  } else {
    design <- model.matrix(~ condition + ., data = covariates)
  }

  if (is_log) {
    fit <- eBayes(lmFit(expr, design), trend = TRUE)
    filter <- rowMeans(expr)
  } else {
    dge <- calcNormFactors(DGEList(expr))
    v <- voom(dge, design, plot = FALSE)
    fit <- eBayes(lmFit(v, design))
    filter <- rowMeans(cpm(dge))
  }
  tt <- topTable(fit, coef = "conditioncase", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  indep <- independent_filter(tt$P.Value, filter)
  tt$adj.P.Val <- indep$padj
  attr(tt, "padj_filter_quantile") <- indep$theta
  tt
}


# DESeq2's independent filtering: BH on genes above the mean-expression quantile
# that gives the most hits, with padj NA below it
independent_filter <- function(p, filter, alpha = 0.05) {
  lower <- mean(filter == 0)
  theta <- seq(lower, if (lower < 0.95) 0.95 else 1, length.out = 50)
  padj <- sapply(theta, function(t) {
    keep <- filter >= quantile(filter, t)
    out <- rep(NA_real_, length(p))
    out[keep] <- p.adjust(p[keep], method = "BH")
    out
  })
  n_rej <- colSums(padj < alpha, na.rm = TRUE)
  j <- 1
  if (max(n_rej) > 10) {
    fit <- lowess(n_rej ~ theta, f = 1 / 5)
    resid <- n_rej[n_rej > 0] - fit$y[n_rej > 0]
    above <- which(n_rej > max(fit$y) - sqrt(mean(resid^2)))
    if (length(above)) j <- above[1]
  }
  list(padj = padj[, j], theta = theta[j])
}


run_svaseq_safe <- function(counts, mod, mod0, sig_id, is_log = FALSE) {

  # num.sv uses random permutations, so seed it for reproducible SVA signatures
  set.seed(1234)
  n_est <- tryCatch(num.sv(counts, mod), error = function(e) 0)

  if (n_est <= 0) return(NULL)

  for (k in seq(n_est, 1, by = -1)) {
    sv_try <- tryCatch(
      if (is_log) sva(counts, mod, mod0, n.sv = k) else svaseq(counts, mod, mod0, n.sv = k),
      error = function(e) NULL
    )
    if (!is.null(sv_try)) return(sv_try)
  }

  return(NULL)
}


# Replicate consistency (L1000 distil_cc_q75) from case-control pairs sharing no sample
replicate_consistency <- function(E, condition, max_pairs = 200) {
  E <- E[rowMeans(E) >= median(rowMeans(E)), , drop = FALSE]
  ca <- which(condition == "case")
  co <- which(condition == "control")
  pairs <- expand.grid(i = seq_along(ca), k = seq_along(ca), a = seq_along(co), b = seq_along(co))
  pairs <- pairs[pairs$i < pairs$k & pairs$a != pairs$b, ]
  set.seed(1234)
  if (nrow(pairs) > max_pairs) pairs <- pairs[sample(nrow(pairs), max_pairs), ]
  rho <- mapply(function(i, k, a, b) {
    cor(E[, ca[i]] - E[, co[a]], E[, ca[k]] - E[, co[b]], method = "spearman")
  }, pairs$i, pairs$k, pairs$a, pairs$b)
  # Replicate signatures with no variance have no correlation
  rho <- rho[!is.na(rho)]
  c(n_genes_cc = nrow(E), n_pairs = length(rho),
    cc_median = if (length(rho)) median(rho) else NA_real_,
    cc_q75 = if (length(rho)) unname(quantile(rho, 0.75)) else NA_real_)
}


# Each sample's median correlation with its own arm and the other arm, to flag outliers
sample_arm_cor <- function(E, condition) {
  E <- E[rowMeans(E) >= median(rowMeans(E)), , drop = FALSE]
  r <- cor(E, method = "spearman")
  own <- other <- numeric(ncol(E))
  for (i in seq_len(ncol(E))) {
    same <- setdiff(which(condition == condition[i]), i)
    own[i] <- median(r[i, same])
    other[i] <- median(r[i, condition != condition[i]])
  }
  list(own = own, other = other)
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
ct <- read.delim(args$counts, check.names = FALSE)
counts <- as.matrix(ct[, -1])
rownames(counts) <- ct[[1]]

ctrl <- parseSampleList(row$control_samples)
case <- parseSampleList(row$case_samples)

samples_present <- intersect(c(ctrl, case), colnames(counts))
ctrl_present <- intersect(ctrl, samples_present)
case_present <- intersect(case, samples_present)

# Published under skipped/ for the coverage table
skip <- function(reason) {
  message("Skipping ", sig_id, ": ", reason)
  dir.create(file.path(args$out_dir, "skipped"), showWarnings = FALSE)
  writeLines(reason, file.path(args$out_dir, "skipped", paste0(sig_id, ".txt")))
  quit(status = 0)
}

if (length(ctrl_present) < 2 || length(case_present) < 2) {
  skip(paste0("fewer than 2 control or case samples in the data (control ", length(ctrl_present), " of ",
              length(ctrl), ", case ", length(case_present), " of ", length(case), ")"))
}

# Check that there aren't overlapping samples
overlapping_samples <- intersect(ctrl_present, case_present)

if (length(overlapping_samples) > 0) {
  skip(paste("samples in both case and control:", paste(overlapping_samples, collapse = ", ")))
}

counts <- counts[, samples_present, drop = FALSE]
condition <- ifelse(samples_present %in% ctrl_present, "control", "case")

# XIST and Y-gene expression before filtering, as arms of different sex suggest mislabelling
sex_expr <- if (is_log) counts else cpm(counts, log = TRUE, prior.count = 1)
marker <- function(ids) {
  ids <- intersect(ids, rownames(sex_expr))
  if (!length(ids)) return(rep(NA_real_, ncol(sex_expr)))
  colMeans(sex_expr[ids, , drop = FALSE], na.rm = TRUE)
}
xist <- marker("7503")
y_score <- marker(c("6192", "8653", "8284", "7404", "9086"))

# Only a light filter here, so the target keeps a logFC. Low genes are handled in padj.
if (is_log) {
  counts <- counts[complete.cases(counts), , drop = FALSE]
} else {
  keep <- filterByExpr(DGEList(counts), model.matrix(~ condition))
  counts <- counts[keep, , drop = FALSE]
}

# Broken or near-empty libraries leave almost nothing (0 or 1 genes crashed limma),
# far below the atlas min_genes, so record them as skipped
min_filtered_genes <- 1000
if (nrow(counts) < min_filtered_genes) {
  skip(sprintf("%d genes pass the expression filter (fewer than %d)", nrow(counts), min_filtered_genes))
}

# limma
res <- run_limma(counts, condition, is_log = is_log)

write.table(res[,c("gene","logFC")],
            file.path(full_paths["limma_fc"], paste0(row$sig_id, ".txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

write.table(res[,c("gene","adj.P.Val")],
            file.path(full_paths["limma_padj"], paste0(row$sig_id, ".txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

# voom object for chdir, or the log matrix as is
design <- model.matrix(~ factor(condition, levels=c("control","case")))
if (!is_log) dge <- calcNormFactors(DGEList(counts))
v <- if (is_log) list(E = counts) else voom(dge, design, plot=FALSE)

cd <- run_chdir(v, condition)
write.table(cd,
            file.path(full_paths["chrdir"], paste0(row$sig_id, "_chdir.txt")),
            sep="\t", quote=FALSE, row.names=FALSE)

# Signature QC, after LINCS L1000 distil_ss and distil_cc_q75
dir.create(file.path(args$out_dir, "qc"), showWarnings = FALSE)
sample_cor <- sample_arm_cor(v$E, condition)
qc <- data.frame(
  sig_id = sig_id,
  n_case = length(case_present), n_control = length(ctrl_present),
  n_genes = nrow(res),
  n_genes_padj = sum(!is.na(res$adj.P.Val)),
  padj_filter_quantile = round(attr(res, "padj_filter_quantile"), 3),
  n_sig_padj05 = sum(res$adj.P.Val < 0.05, na.rm = TRUE),
  n_sig_padj05_lfc1 = sum(res$adj.P.Val < 0.05 & abs(res$logFC) >= 1, na.rm = TRUE),
  as.list(replicate_consistency(v$E, condition)),
  arm_cor_min = min(sample_cor$own, na.rm = TRUE),
  n_samples_closer_to_other_arm = sum(sample_cor$other > sample_cor$own, na.rm = TRUE)
)
write.table(qc, file.path(args$out_dir, "qc", paste0(sig_id, "_qc.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Per sample: correlation with its own arm and the other arm, and sex markers
write.table(
  data.frame(sig_id = sig_id, sample = colnames(counts), arm = condition,
             arm_cor_own = sample_cor$own, arm_cor_other = sample_cor$other,
             xist = unname(xist), y_score = unname(y_score)),
  file.path(args$out_dir, "qc", paste0(sig_id, "_samples.txt")),
  sep = "\t", quote = FALSE, row.names = FALSE)

# SVA
mod  <- model.matrix(~ condition)
mod0 <- model.matrix(~ 1, data = data.frame(condition = condition))  # fix: supply data

svobj <- run_svaseq_safe(counts, mod, mod0, sig_id, is_log)

if (!is.null(svobj) && svobj$n.sv > 0) {

  svdf <- as.data.frame(svobj$sv)
  colnames(svdf) <- paste0("SV", seq_len(ncol(svdf)))

  resb <- run_limma(counts, condition, svdf, is_log)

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

  v_sva <- if (is_log) list(E = counts) else voom(dge, design_sva, plot = FALSE)

  cd_b <- run_chdir(v_sva, condition, svobj, design)
  write.table(cd_b,
              file.path(full_paths["chrdir_sva"], paste0(row$sig_id, "_chdir_batch.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
