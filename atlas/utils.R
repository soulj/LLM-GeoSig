## The release these resources are published as. Recorded in each colData
## resource so an object in hand can be traced back to the deposit it came
## from. source_doi is filled in once the Zenodo version exists.

build_version <- "2.2.0"
source_doi <- NA_character_

## The three atlases. Each is built with all four methods below, from the
## signature folders the pipeline wrote for that source. qc_source is the
## source name the pipeline's per-signature QC table uses. Arrays drop the
## lowest-expressed quarter of probes, so a ~13,000-gene chip such as
## HG-U133A ends below the RNA-seq gene minimum.

atlas_metadata <- list(
  geo_rnaseq = list(
    description = "NCBI GEO RNA-seq counts",
    qc_source = "geo_counts",
    min_genes = 10000L
  ),
  archs4_rnaseq = list(
    description = "ARCHS4 RNA-seq counts",
    qc_source = "archs4_rnaseq",
    min_genes = 10000L
  ),
  geo_array = list(
    description = "NCBI GEO microarray intensities",
    qc_source = "geo_array",
    min_genes = 5000L
  )
)

## The four methods, and the folders under an atlas's signature directory
## that hold them. The first assay named is the one the colData columns
## target_gene_percentile, n_genes_measured and the reproducibility
## percentiles are computed on.

method_metadata <- list(
  chrdir = list(
    method = "Characteristic direction",
    batch_correction = FALSE,
    ref_metric = "chrdir",
    default_metric = "chrdir",
    dirs = c(chrdir = "chrdir")
  ),
  chrdir_sva = list(
    method = "Characteristic direction",
    batch_correction = TRUE,
    ref_metric = "chrdir",
    default_metric = "chrdir",
    dirs = c(chrdir = "chrdir_sva")
  ),
  limma = list(
    method = "limma",
    batch_correction = FALSE,
    ref_metric = c("pi", "log2fc"),
    default_metric = "pi",
    dirs = c(log2fc = "limma_fc", padj = "limma_padj")
  ),
  limma_sva = list(
    method = "limma",
    batch_correction = TRUE,
    ref_metric = c("pi", "log2fc"),
    default_metric = "pi",
    dirs = c(log2fc = "limma_sva_fc", padj = "limma_sva_padj")
  )
)

## Resource names, which are the file names without the extension. The gene
## annotation is one resource shared by all twelve builds.

resource_name <- function(atlas, method) {
  paste("perturbMatch", atlas, method, sep = "_")
}
row_data_name <- "perturbMatch_gene_rowData"


#' Read a pipeline TSV
#'
#' Quoting is disabled because the NCBI gene annotation carries unbalanced
#' quotes in gene descriptions, and names are kept verbatim so that columns
#' such as adj.P.Val can be selected by their pipeline name.
#'
#' @param path Path to a tab separated file.
#'
#' @return A data frame.
#'
#' @noRd
read_tsv_file <- function(path) {
  read.delim(
    path,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}


#' Extract signature identifiers from filenames
#'
#' @param x Character vector of file paths.
#'
#' @return Character vector of signature identifiers.
#'
#' @noRd
signature_id <- function(x) {
  x <- basename(x)

  x <- sub("_chdir(_batch)?\\.txt$", "", x)

  sub("\\.txt$", "", x)
}


#' Build an assay matrix from a directory of signature files
#'
#' @param directory Directory containing signature files.
#' @param value_column Column name containing assay values.
#' @param signature_metadata Data frame containing signature metadata,
#'   with at least a \code{sig_id} column.
#' @param gene_ids Character vector of stable gene identifiers.
#' @param min_genes Minimum number of genes required in a signature file.
#'   Signatures with fewer rows are excluded. Default: \code{10000}.
#'
#' @return A list with the numeric matrix (genes x signatures) and the
#'   column metadata of the retained signatures.
#'
#' @noRd
build_assay <- function(
  directory,
  value_column,
  signature_metadata,
  gene_ids,
  min_genes = 10000L
) {
  files <- list.files(
    directory,
    pattern = "\\.txt$",
    full.names = TRUE
  )

  if (!length(files)) {
    stop("No files found in directory: ", directory)
  }

  sig_ids <- vapply(files, signature_id, character(1))

  known <- sig_ids %in% signature_metadata$sig_id
  files <- files[known]
  sig_ids <- sig_ids[known]

  nr <- length(gene_ids)
  nc <- length(sig_ids)
  assay_matrix <- matrix(
    NA_real_,
    nrow = nr,
    ncol = nc,
    dimnames = list(gene_ids, sig_ids)
  )

  excluded <- character(0)
  cols_written <- logical(nc)

  for (i in seq_along(files)) {
    dat <- read_tsv_file(files[[i]])

    if (nrow(dat) < min_genes) {
      excluded <- c(excluded, sig_ids[[i]])
      next
    }

    idx <- match(as.character(dat$gene), gene_ids)
    mapped <- !is.na(idx)

    assay_matrix[idx[mapped], i] <- dat[[value_column]][mapped]
    cols_written[[i]] <- TRUE
  }

  if (length(excluded)) {
    message(
      "Excluded ",
      length(excluded),
      " signature(s) with fewer than ",
      min_genes,
      " genes: ",
      paste(excluded, collapse = ", ")
    )
  }

  assay_matrix <- assay_matrix[, cols_written, drop = FALSE]
  sig_ids <- sig_ids[cols_written]

  if (!ncol(assay_matrix)) {
    stop(
      "No signatures remain after applying min_genes filter (",
      min_genes,
      "). Consider lowering min_genes."
    )
  }

  coldata <- signature_metadata[
    match(sig_ids, signature_metadata$sig_id),
    ,
    drop = FALSE
  ]

  list(
    assay = assay_matrix,
    coldata = coldata
  )
}


#' Compute the per-signature percentile rank of a target gene
#'
#' @param assay_matrix A numeric matrix with gene identifiers as rownames
#'   and signature identifiers as colnames.
#' @param entrez_ids Character vector of target gene Entrez IDs, one per
#'   signature column.
#'
#' @return Named numeric vector of percentile ranks (0-100), \code{NA}
#'   where the target gene is missing or unmeasured.
#'
#' @noRd
target_gene_percentile <- function(assay_matrix, entrez_ids) {
  stopifnot(length(entrez_ids) == ncol(assay_matrix))

  vapply(
    seq_along(entrez_ids),
    function(i) {
      gene_id <- entrez_ids[[i]]

      if (is.na(gene_id)) {
        return(NA_real_)
      }

      col_values <- assay_matrix[, i]

      if (!gene_id %in% rownames(assay_matrix)) {
        return(NA_real_)
      }
      if (is.na(col_values[[gene_id]])) {
        return(NA_real_)
      }

      # rank() with na.last = NA drops the NAs and reindexes, so look up by
      # gene name rather than by original row position
      ranked <- rank(col_values, na.last = NA, ties.method = "average")

      ranked[[gene_id]] / length(ranked) * 100
    },
    numeric(1)
  )
}


#' Write the assays of one build to its HDF5 resource
#'
#' Each resource is one file, so the assays go into a single HDF5 file with
#' one named dataset each. The colData is written separately by
#' \code{write_coldata()}, once its columns have been computed from this file.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param h5 Path of the HDF5 file to write.
#' @param chunkdim Chunk dimensions passed to \code{writeHDF5Array}.
#' @param level Compression level passed to \code{writeHDF5Array}.
#'
#' @return Invisibly, \code{h5}.
#'
#' @noRd
write_assays <- function(se, h5, chunkdim = NULL, level = 6L) {
  if (file.exists(h5)) {
    unlink(h5)
  }

  # padj reaches 1e-275, far below the smallest float32, so it is the one assay
  # stored at full precision. The others round-trip through float32 with a
  # relative error of 6e-8 and unchanged per-signature gene ranking.
  f64_assays <- "padj"

  for (assay_name in SummarizedExperiment::assayNames(se)) {
    h5_type <- if (assay_name %in% f64_assays) {
      "H5T_IEEE_F64LE"
    } else {
      "H5T_IEEE_F32LE"
    }

    HDF5Array::writeHDF5Array(
      SummarizedExperiment::assay(se, assay_name, withDimnames = FALSE),
      filepath = h5,
      name = assay_name,
      H5type = h5_type,
      chunkdim = chunkdim,
      level = level,
      # Dimnames come from the rowData and colData resources, writing them
      # here would repeat the gene identifiers in every file
      with.dimnames = FALSE
    )
  }

  invisible(h5)
}


#' Write the colData resource of one build
#'
#' The colData is fetched by both packages before anything else, and is the
#' only resource fetched when the assays are not wanted, so it is what carries
#' the description of the build. assay_bytes is only knowable once the HDF5
#' file has been written, which is why it is attached here.
#'
#' @param col_data The \code{DataFrame} of the build.
#' @param name Resource name of the build, see \code{resource_name()}.
#' @param output_dir Output directory.
#' @param metadata Named list describing the build.
#' @param assay_names Names of the datasets in the build's HDF5 file.
#'
#' @return Invisibly, the path to the colData file.
#'
#' @noRd
write_coldata <- function(col_data, name, output_dir, metadata, assay_names) {
  h5 <- file.path(output_dir, paste0(name, "_assays.h5"))
  S4Vectors::metadata(col_data) <- c(
    list(dataset = name),
    metadata,
    list(assay_names = assay_names, assay_bytes = file.size(h5))
  )

  f <- file.path(output_dir, paste0(name, "_colData.rds"))
  saveRDS(col_data, f)

  invisible(f)
}


#' Read every block of an HDF5 file back
#'
#' A damaged HDF5 file reads correctly in places and errors elsewhere, so the
#' whole of each assay is walked rather than sampled.
#'
#' @param h5 Path to an HDF5 file.
#' @param assay_names Names of the datasets written into the file.
#' @param block_size Number of columns read per block.
#'
#' @return Invisibly \code{TRUE}, or an error naming the first unreadable
#'   block.
#'
#' @noRd
verify_h5 <- function(h5, assay_names, block_size = 200L) {
  for (assay_name in assay_names) {
    a <- HDF5Array::HDF5Array(h5, assay_name)

    for (start in seq(1L, ncol(a), by = block_size)) {
      end <- min(start + block_size - 1L, ncol(a))

      readable <- tryCatch(
        {
          sum(as.matrix(a[, start:end]), na.rm = TRUE)
          TRUE
        },
        error = function(e) FALSE
      )

      if (!readable) {
        stop(
          "Unreadable block in ",
          h5,
          ", assay '",
          assay_name,
          "', columns ",
          start,
          "-",
          end,
          call. = FALSE
        )
      }
    }
  }

  invisible(TRUE)
}
