#!/usr/bin/env Rscript

library(argparse)
library(jsonlite)

parser <- ArgumentParser(description = "Normalise one GEO array series from its raw files")

parser$add_argument("--raw_dir", required = TRUE, help = "<GSE> folder written by download_arrays.py")
parser$add_argument("--chips", required = TRUE, help = "assets/array_chips.tsv")
parser$add_argument("--probe_map", required = TRUE, help = "probe map written by build_probe_maps.py")
parser$add_argument("--out_dir", default = ".")

args <- parser$parse_args()

platform <- read.delim(file.path(args$raw_dir, "platform.tsv"), stringsAsFactors = FALSE)
gse <- platform$gse
raw_files <- list.files(args$raw_dir, "\\.(cel|txt)(\\.gz)?$", ignore.case = TRUE, full.names = TRUE)
matrix_file <- file.path(args$raw_dir, "series_matrix.txt.gz")
chips <- read.delim(args$chips, colClasses = "character", na.strings = "")

# Falls back on the series matrix if the raw files can't be used. Skipped series still get a JSON.
raw_reason <- NULL
skip <- function(reason) {
  if (is.null(raw_reason) && file.exists(matrix_file)) {
    from_series_matrix(reason)
    quit(status = 0)
  }
  message(gse, ": ", reason, ", skipping")
  write_json(c(list(gse = gse, gpl = platform$gpl, maker = platform$maker, status = "skipped", reason = reason),
               if (!is.null(raw_reason)) list(raw_reason = raw_reason)),
             file.path(args$out_dir, paste0(gse, "_array.json")), auto_unbox = TRUE, pretty = TRUE)
  quit(status = 0)
}

# Agilent design ID from the FEPARAMS block, the pattern name or the slide barcode. NA if not Agilent.
fe_design <- function(f) {
  l <- readLines(f, n = 10, warn = FALSE)
  h <- strsplit(l[nzchar(l)], "\t", useBytes = TRUE)
  if (length(h) < 3 || !identical(h[[2]][1], "FEPARAMS")) return(NA)
  fields <- h[[3]][match(c("Grid_Name", "FeatureExtractor_DesignFileName", "FeatureExtractor_PatternName",
                           "FeatureExtractor_Barcode"), h[[2]])]
  fields <- sub(".*[\\\\/]", "", fields[!is.na(fields)], useBytes = TRUE)
  design <- regmatches(fields, regexpr("(?<![0-9])0[0-9]{5}(?![0-9])", fields, perl = TRUE, useBytes = TRUE))
  if (length(design) > 0) return(design[1])
  barcode <- regmatches(fields, regexpr("(?<![0-9])25[0-9]{10}(?![0-9])", fields, perl = TRUE, useBytes = TRUE))
  if (length(barcode) > 0) paste0("0", substr(barcode[1], 3, 7)) else NA
}

# Column names of the features table
fe_columns <- function(f) {
  l <- readLines(f, n = 50, warn = FALSE)
  strsplit(grep("\tProbeName\t", l, value = TRUE, useBytes = TRUE)[1], "\t", useBytes = TRUE)[[1]]
}

# Check CELs in a separate R process, as corrupt ones can segfault affyio. Returns "ok" or the problem.
check_cels <- function(files) {
  code <- tempfile(fileext = ".R")
  writeLines(c(
    "args <- commandArgs(TRUE)",
    "for (f in readLines(args[1])) {",
    "  r <- tryCatch({",
    "    v <- affyio::read.celfile(f, intensity.means.only = TRUE)$INTENSITY$MEAN",
    "    if (!all(is.finite(v))) \"non-finite intensities\"",
    "    else if (min(v) < 0 || max(v) > 1e6) \"intensities out of range\" else \"ok\"",
    "  }, error = function(e) gsub(\"[[:space:]]+\", \" \", conditionMessage(e)))",
    "  cat(f, \"\\t\", r, \"\\n\", sep = \"\", file = args[2], append = TRUE)",
    "}"), code)
  status <- setNames(rep(NA_character_, length(files)), files)
  while (anyNA(status)) {
    todo <- tempfile()
    log <- tempfile()
    writeLines(names(status)[is.na(status)], todo)
    file.create(log)
    system2(file.path(R.home("bin"), "Rscript"), c(code, todo, log), stdout = FALSE, stderr = FALSE)
    done <- do.call(rbind, strsplit(readLines(log), "\t", fixed = TRUE))
    if (!is.null(done)) status[done[, 1]] <- done[, 2]
    # The process died on the first file it didn't log
    if (anyNA(status)) status[which(is.na(status))[1]] <- "R crashed reading it"
  }
  status
}

# Read an Illumina non-normalised file of varying layout into signal and detection matrices, or NULL
read_illumina <- function(f) {
  lines <- readLines(f, warn = FALSE)
  first <- grep("ILMN_[0-9]+", lines, useBytes = TRUE)[1]
  if (is.na(first)) return(NULL)
  # Values with digit-group commas ("1,062,637") can't be read back
  probe_lines <- lines[first:min(first + 199, length(lines))]
  if (mean(grepl("(^|\t)\"?[0-9]{1,3}(,[0-9]{3})+\"?(\t|$)", probe_lines, useBytes = TRUE)) > 0.5)
    skip("signal values written with digit-group commas")
  tab <- read.delim(f, skip = first - 2, check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "null"), comment.char = "")
  # Latin-1 sample names, e.g. a µ in a dose
  names(tab) <- ifelse(validUTF8(names(tab)), names(tab), iconv(names(tab), "latin1", "UTF-8"))
  # Usually the first column, but full GenomeStudio exports start with the symbol
  id_col <- which(grepl("^ILMN_[0-9]+$", unlist(tab[1, ])))[1]
  tab <- tab[grepl("^ILMN_", tab[[id_col]]), ]
  cols <- names(tab)
  is_det <- grepl("det|pval|p[ _.-]?value|[ _.-]p$", cols, ignore.case = TRUE) | cols == ""
  is_other <- grepl(paste0("stdev|nbead|beads|stderr|symbol|definition|accession|chromosome|search_key|",
                           "ilmn_gene|refseq|entrez|unigene|seq|synonym|transcript|species|source|address|",
                           "^min|^max|^gene|^chr|^gi$|^id$|probe|cytoband|ontology|status|reporter|^name$|",
                           "target|coordinates|\\.sd$|nouts"), cols, ignore.case = TRUE) | seq_along(cols) == id_col
  num <- function(j) matrix(suppressWarnings(as.numeric(as.matrix(tab[j]))), nrow(tab), length(j),
                            dimnames = list(tab[[id_col]], cols[j]))
  sig <- num(which(!is_det & !is_other))
  sig <- sig[, colSums(!is.na(sig)) > 0, drop = FALSE]
  det <- num(which(is_det))
  # Detection columns need one per signal column, each varying
  if (ncol(det) != ncol(sig) || all(is.na(det)) ||
      any(apply(det, 2, function(d) length(unique(na.omit(d))) < 10))) det <- NULL
  # BeadStudio 3 files also give each probe's array address, for read_illumina_samples
  address <- grep("^(probe_?id|array_address(_id)?)$", cols, ignore.case = TRUE)
  list(sig = sig, det = det, address = if (length(address)) tab[[address[1]]])
}

# One BeadStudio file per GSM, with old TargetIDs translated through the array address
read_illumina_samples <- function(files, ids_file) {
  gsm <- sub("\\.txt(\\.gz)?$", "", basename(files), ignore.case = TRUE)
  per <- lapply(files, read_illumina)
  n_sig <- sapply(per, function(r) if (is.null(r)) 0 else ncol(r$sig))
  if (any(n_sig != 1)) skip(paste0("per-sample Illumina files without one signal column (", paste(gsm[n_sig != 1], collapse = ", "), ")"))
  ids <- if (file.exists(ids_file)) read.delim(ids_file, colClasses = "character")
  translated <- FALSE
  per <- lapply(per, function(r) {
    if (!is.null(ids) && mean(rownames(r$sig) %in% ids$ID) < 0.5) {
      if (is.null(r$address)) skip("per-sample Illumina files use old probe IDs and have no array address to translate them")
      probe <- ids$ID[match(r$address, ids$Array_Address_Id)]
      keep <- !is.na(probe) & !duplicated(probe)
      r$sig <- r$sig[keep, , drop = FALSE]
      rownames(r$sig) <- probe[keep]
      if (!is.null(r$det)) {
        r$det <- r$det[keep, , drop = FALSE]
        rownames(r$det) <- probe[keep]
      }
      translated <<- TRUE
    }
    r
  })
  common <- Reduce(intersect, lapply(per, function(r) rownames(r$sig)))
  if (length(common) == 0) skip("per-sample Illumina files share no probes")
  bind <- function(part) {
    m <- do.call(cbind, lapply(per, function(r) r[[part]][common, , drop = FALSE]))
    colnames(m) <- gsm
    m
  }
  list(sig = bind("sig"), det = if (all(sapply(per, function(r) !is.null(r$det)))) bind("det"),
       probe_ids = if (translated) paste("TargetIDs translated to", platform$gpl, "IDs through Array_Address_Id"))
}

# Match columns to GSMs by label and by correlation with the series matrix. Skip if they disagree.
match_illumina <- function(sig, raw_dir) {
  norm <- function(x) trimws(gsub("[[:space:][:punct:]]+", " ", tolower(x)))
  label <- sub("[ ._-]*avg[ ._-]*signal[ ._-]*", " ", colnames(sig), ignore.case = TRUE)
  s <- read.delim(file.path(raw_dir, "samples.tsv"), colClasses = "character")
  s <- rbind(s, transform(s, text = sub("^[^:]*: ", "", text)))
  s$text <- norm(s$text)
  by_label <- sapply(norm(label), function(l) {
    g <- unique(s$gsm[s$text == l])
    if (length(g) != 1 && nchar(l) >= 4) g <- unique(s$gsm[grepl(paste0("(^| )", l, "( |$)"), s$text)])
    if (length(g) == 1) g else NA
  }, USE.NAMES = FALSE)
  gsm_id <- ifelse(grepl("GSM[0-9]+", label), sub(".*(GSM[0-9]+).*", "\\1", label), NA)
  by_label <- ifelse(gsm_id %in% s$gsm, gsm_id, by_label)
  by_label[by_label %in% by_label[duplicated(by_label, incomparables = NA)]] <- NA

  by_corr <- rep(NA, ncol(sig))
  matrix_file <- file.path(raw_dir, "series_matrix.txt.gz")
  if (file.exists(matrix_file)) {
    m <- readLines(matrix_file)
    m <- m[(grep("^!series_matrix_table_begin", m) + 1):(grep("^!series_matrix_table_end", m) - 1)]
    m <- as.matrix(read.delim(text = m, row.names = 1, check.names = FALSE, na.strings = c("", "NA", "null")))
    m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
    common <- intersect(rownames(sig), rownames(m))
    if (is.numeric(m) && ncol(m) > 1 && length(common) >= 1000) {
      centre <- function(x) {
        if (max(x, na.rm = TRUE) > 50) x <- log2(pmax(x, 1))
        x - rowMeans(x, na.rm = TRUE)
      }
      a <- centre(sig[common, , drop = FALSE])
      b <- centre(m[common, , drop = FALSE])
      ok <- complete.cases(a, b)
      r <- cor(a[ok, , drop = FALSE], b[ok, , drop = FALSE])
      best <- apply(r, 1, which.max)
      margin <- apply(r, 1, function(x) -diff(sort(x, decreasing = TRUE)[1:2]))
      mutual <- apply(r, 2, which.max)[best] == seq_along(best)
      by_corr[mutual & margin >= 0.02] <- colnames(m)[best[mutual & margin >= 0.02]]
    }
  }
  if (any(by_label != by_corr, na.rm = TRUE)) return(NULL)
  gsm <- ifelse(is.na(by_label), by_corr, by_label)
  gsm[gsm %in% gsm[duplicated(gsm, incomparables = NA)]] <- NA
  list(gsm = gsm, n_by_label = sum(!is.na(by_label)), n_by_correlation = sum(!is.na(by_corr)),
       unmatched_columns = colnames(sig)[is.na(gsm)])
}

# The series matrix values and data processing text, or NULL when the table is empty
read_series_matrix <- function(f) {
  m <- readLines(f)
  processing <- sub("^[^\t]*\t", "", grep("^!Sample_data_processing\t", m, value = TRUE))
  processing <- unique(gsub("^\"|\"$", "", unlist(strsplit(processing, "\t"))))
  begin <- grep("^!series_matrix_table_begin", m)
  end <- grep("^!series_matrix_table_end", m)
  if (length(begin) == 0 || length(end) == 0 || end - begin < 3) return(NULL)
  tab <- read.delim(text = m[(begin + 1):(end - 1)], row.names = 1, check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "null"))
  list(values = matrix(suppressWarnings(as.numeric(as.matrix(tab))), nrow(tab), dimnames = dimnames(tab)),
       processing = processing)
}

# Series matrix fallback: each sample must look log2 or linear. Centred values, ratios and small panels are skipped.
from_series_matrix <- function(reason) {
  raw_reason <<- reason
  message(gse, ": ", reason, ", using the series matrix")
  chip <- chips[which(chips$gpl == platform$gpl)[1], ]
  if (is.na(chip$chip)) skip(paste("no probe map for", platform$gpl))
  sm <- read_series_matrix(matrix_file)
  if (is.null(sm)) skip("no values in the series matrix")
  x <- sm$values
  # CodeLink writes -9999 for missing values
  x[x <= -9999] <- NA
  x <- x[, colSums(!is.na(x)) > 0, drop = FALSE]
  if (ncol(x) == 0) skip("no values in the series matrix")
  x <- x[complete.cases(x), , drop = FALSE]
  if (nrow(x) < 5000) skip("fewer than 5000 probes with values in the series matrix")
  maxes <- apply(x, 2, max)
  scale <- unique(ifelse(maxes > 50, "linear", ifelse(maxes <= 25 & apply(x, 2, median) >= 3, "log2", NA)))
  if (anyNA(scale)) skip("series matrix values are centred, ratios or on an unknown scale")
  if (length(scale) > 1) skip("series matrix samples are on different scales")
  if (scale == "linear") x <- log2(pmax(x, 1))
  expr <- limma::normalizeBetweenArrays(x, method = "quantile")
  method <- paste0("GEO series matrix (submitter-processed, ", scale, "), ", if (scale == "linear") "log2, ",
                   "limma::normalizeBetweenArrays(method = \"quantile\")")
  write_series(expr, chip, method, c("limma", if (!is.na(chip$annotation_db)) chip$annotation_db),
               list(raw_reason = reason, data_processing = I(sm$processing)))
}

# Map probes to Entrez, keeping the highest-mean probe per gene, and write the outputs
write_series <- function(expr, chip, method, pkgs, info) {
  if (is.na(chip$annotation_db)) {
    map <- read.delim(args$probe_map, colClasses = "character")
    map <- map[map$chip == chip$chip, c("probe", "ensembl_gene", "entrez", "status", "source")]
    probe_map <- paste(c(if (!is.na(chip$ensembl_array)) paste("Ensembl 107", chip$ensembl_array),
                         if (!is.na(chip$gpl)) paste(chip$gpl, "annotation")), collapse = " + ")
  } else {
    # Not in Ensembl's maps, so use the Bioconductor annotation package
    db <- getExportedValue(chip$annotation_db, chip$annotation_db)
    map <- AnnotationDbi::select(db, rownames(expr), "ENTREZID", keytype = "PROBEID")
    map <- aggregate(ENTREZID ~ PROBEID, map, function(e) paste(sort(unique(e)), collapse = ","), na.action = na.pass)
    map <- data.frame(probe = map$PROBEID, ensembl_gene = NA, entrez = map$ENTREZID,
                      status = ifelse(grepl(",", map$ENTREZID), "several genes",
                                      ifelse(map$ENTREZID == "", "no entrez", "mapped")),
                      source = chip$annotation_db)
    probe_map <- paste(chip$annotation_db, packageVersion(chip$annotation_db))
  }

  # One row per gene: the probe with the highest mean
  probes <- data.frame(probe = rownames(expr), mean = round(rowMeans(expr), 4))
  probes <- merge(probes, map, by = "probe", all.x = TRUE)
  probes$status[is.na(probes$status)] <- "no map"
  probes <- probes[order(-probes$mean), ]
  probes$status[probes$status == "mapped" & duplicated(probes[c("entrez", "status")])] <- "lower-mean duplicate"
  probes$status[probes$status == "mapped"] <- "kept"
  kept <- probes[probes$status == "kept", ]
  # e.g. old BeadStudio exports with ILMN_ IDs from before the current numbering
  if (nrow(kept) == 0) skip("no probes mapped to genes")

  out <- data.frame(GeneID = kept$entrez, round(expr[kept$probe, , drop = FALSE], 4), check.names = FALSE)
  write.table(out, gzfile(file.path(args$out_dir, paste0(gse, "_array.tsv.gz"))),
              sep = "\t", quote = FALSE, row.names = FALSE)

  write.table(probes, gzfile(file.path(args$out_dir, paste0(gse, "_array_probes.tsv.gz"))),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  write_json(c(list(
    gse = gse, gpl = platform$gpl, maker = platform$maker, status = "normalised", chip = chip$chip,
    method = method, probe_map = probe_map,
    packages = setNames(lapply(pkgs, function(p) as.character(packageVersion(p))), pkgs),
    n_samples = ncol(expr), n_probes = nrow(expr),
    pct_probes_mapped = round(100 * mean(probes$status %in% c("kept", "lower-mean duplicate")), 1),
    n_genes = nrow(kept), samples = colnames(expr)
  ), info), file.path(args$out_dir, paste0(gse, "_array.json")), auto_unbox = TRUE, pretty = TRUE)
}

# Series with no usable raw files on GEO were downloaded for the series matrix alone
if (platform$maker == "series matrix") skip(platform$reason)

# The chip in the raw files picks the method, except for Illumina where it is the GPL
matching <- NULL
dropped <- NULL
if (platform$maker == "Illumina") {
  chip_name <- platform$gpl
} else if (platform$maker == "Agilent") {
  # Files naming no design are taken to be on the design the others name
  designs <- sapply(raw_files, fe_design)
  if (length(unique(na.omit(designs))) == 1) designs[is.na(designs)] <- na.omit(designs)[1]
  chip_name <- unique(designs)
} else {
  # Normalise the readable CELs. CALCULATE_SIGNATURE skips groups left too small.
  cel_status <- check_cels(raw_files)
  bad <- cel_status != "ok"
  if (all(bad)) skip("no readable CEL files")
  if (any(bad)) {
    message(gse, ": dropping unreadable CELs: ", paste(basename(raw_files[bad]), collapse = ", "))
    dropped <- list(unreadable_files = as.list(setNames(cel_status[bad], basename(raw_files[bad]))))
    raw_files <- raw_files[!bad]
  }
  chip_name <- unique(sapply(raw_files, function(f) affyio::read.celfile.header(f)$cdfName))
}
if (length(chip_name) > 1) skip(paste0("raw files from several chips (", paste(chip_name, collapse = ", "), ")"))
if (is.na(chip_name)) skip("raw .txt files are not Agilent Feature Extraction output")

chip <- chips[chips$chip == chip_name, ]
# Platforms only read through their series matrix have no method for raw files
if (nrow(chip) == 0 || chip$reader == "series_matrix") skip(paste("no method for chip", chip_name))

message("Processing: ", gse, " (", chip_name, ", ", platform$n_samples, " samples)")

# Normalise
if (chip$reader == "illumina") {
  series_file <- list.files(args$raw_dir, "^non_normalized", full.names = TRUE)
  if (length(series_file) > 0) {
    raw <- read_illumina(series_file)
    if (is.null(raw) || ncol(raw$sig) == 0) skip("no ILMN_ probes or signal columns in the non-normalised file")
    matched <- match_illumina(raw$sig, args$raw_dir)
    if (is.null(matched)) skip("column labels and series matrix disagree")
    if (all(is.na(matched$gsm))) skip("columns could not be matched to GSMs")
    keep <- !is.na(matched$gsm)
    sig <- raw$sig[, keep, drop = FALSE]
    colnames(sig) <- matched$gsm[keep]
    det <- if (!is.null(raw$det)) raw$det[, keep, drop = FALSE]
    matching <- list(column_matching = matched[-1])
  } else {
    raw <- read_illumina_samples(raw_files, file.path(args$raw_dir, "probe_ids.tsv.gz"))
    sig <- raw$sig
    det <- raw$det
    matching <- c(list(column_matching = list(n_by_filename = ncol(sig))), if (!is.null(raw$probe_ids)) list(probe_ids = raw$probe_ids))
  }
  if (max(sig, na.rm = TRUE) <= 20) {
    # Some "non-normalised" files are already log2
    ok <- complete.cases(sig)
    expr <- limma::normalizeBetweenArrays(sig[ok, , drop = FALSE], method = "quantile")
    method <- "already log2 in the file, limma::normalizeBetweenArrays(method = \"quantile\")"
  } else if (!is.null(det)) {
    ok <- complete.cases(sig, det)
    expr <- limma::neqc(sig[ok, , drop = FALSE], detection.p = det[ok, , drop = FALSE])
    method <- "limma::neqc with detection p-values"
  } else {
    ok <- complete.cases(sig)
    expr <- limma::normalizeBetweenArrays(log2(pmax(sig[ok, , drop = FALSE], 1)), method = "quantile")
    method <- "log2, limma::normalizeBetweenArrays(method = \"quantile\") (no detection p-values)"
  }
} else if (chip$reader == "agilent") {
  # Median signal as limma's source = "agilent" reads, else the mean or processed signal
  cols <- fe_columns(raw_files[1])
  ch <- if (any(grepl("^g(Mean|Median|Processed)Signal$", cols))) "g" else "r"
  signal <- c("MedianSignal", "MeanSignal", "ProcessedSignal")
  signal <- signal[paste0(ch, signal) %in% cols & (signal == "ProcessedSignal" | paste0(ch, "BGMedianSignal") %in% cols)][1]
  if (is.na(signal)) skip("no signal columns in the Agilent files")
  columns <- list(G = paste0(ch, signal))
  if (signal != "ProcessedSignal") columns$Gb <- paste0(ch, "BGMedianSignal")
  # Read one file at a time so corrupt or spreadsheet-mangled arrays can be dropped
  num <- function(m) suppressWarnings(matrix(as.numeric(m), nrow(m), dimnames = dimnames(m)))
  per <- lapply(raw_files, function(f) tryCatch(
    limma::read.maimages(f, source = "agilent", columns = columns, annotation = c("ProbeName", "ControlType"),
                         green.only = TRUE, verbose = FALSE),
    error = function(e) gsub("[[:space:]]+", " ", conditionMessage(e))))
  n_features <- sapply(per, function(r) if (is.character(r)) NA else nrow(r))
  usual <- as.integer(names(which.max(table(n_features))))
  problem <- sapply(per, function(r) {
    # Not the bytes after "at", e.g. invalid multibyte string at '<fa><9e>...'
    if (is.character(r)) return(paste("could not be read:", substr(sub(" at '.*", "", r), 1, 100)))
    if (nrow(r) != usual) return("a different number of features from the other files")
    m <- cbind(r$E, r$Eb)
    if (any(is.na(num(m)) & !is.na(m))) "non-numeric signal values" else NA
  })
  bad <- !is.na(problem)
  if (all(bad)) skip("no readable Agilent files")
  if (any(bad)) {
    message(gse, ": dropping unreadable Agilent files: ", paste(basename(raw_files[bad]), collapse = ", "))
    dropped <- list(unreadable_files = as.list(setNames(problem[bad], basename(raw_files[bad]))))
  }
  raw <- do.call(cbind, lapply(per[!bad], function(r) {
    r$E <- num(r$E)
    if (!is.null(r$Eb)) r$Eb <- num(r$Eb)
    r
  }))
  if (is.null(raw$Eb)) {
    # normalizeBetweenArrays takes the log2 of a raw EList
    raw$E <- pmax(raw$E, 1)
    elist <- limma::normalizeBetweenArrays(raw, method = "quantile")
  } else {
    elist <- limma::normalizeBetweenArrays(limma::backgroundCorrect(raw, method = "normexp"), method = "quantile")
  }
  # which(), as the odd feature has no ControlType
  elist <- elist[which(elist$genes$ControlType == 0), ]
  expr <- limma::avereps(elist$E, ID = elist$genes$ProbeName)
  method <- paste0("limma::read.maimages(", paste(unlist(columns), collapse = ", "), "), ",
                   if (!is.null(raw$Eb)) "normexp, ", "quantile, avereps")
} else if (chip$reader == "affy") {
  expr <- Biobase::exprs(affy::rma(affy::ReadAffy(filenames = raw_files)))
  method <- "affy::rma"
} else {
  # Older HuEx CELs name their chip v1, which has no pd package of its own
  cels <- if (is.na(chip$pd_package)) oligo::read.celfiles(raw_files) else oligo::read.celfiles(raw_files, pkgname = chip$pd_package)
  if (is.na(chip$target)) {
    # Clariom S/D are read as plain expression sets, already at transcript cluster level
    expr <- Biobase::exprs(oligo::rma(cels))
    method <- "oligo::rma"
  } else {
    expr <- Biobase::exprs(oligo::rma(cels, target = chip$target))
    method <- paste0("oligo::rma(target = \"", chip$target, "\")")
  }
}
colnames(expr) <- sub("\\.(cel|txt)(\\.gz)?$", "", basename(colnames(expr)), ignore.case = TRUE)

pkgs <- c(if (chip$reader %in% c("agilent", "illumina")) "limma" else c(chip$reader, "affyio"),
          if (!is.na(chip$annotation_db)) chip$annotation_db, if (!is.na(chip$pd_package)) chip$pd_package)
write_series(expr, chip, method, pkgs, c(matching, dropped))
