# Small HG-U133A CEL fixtures with real intensities for a random subset of probe sets.
# Usage: Rscript make_cel_fixture.R <src dir with CEL.gz> <out dir> <n probe sets>
args <- commandArgs(TRUE)
src <- sort(list.files(args[1], "\\.CEL\\.gz$", full.names = TRUE))[1:4]
dir.create(args[2], showWarnings = FALSE, recursive = TRUE)

ab <- affy::ReadAffy(filenames = src)
set.seed(1)
ps <- sort(sample(grep("^AFFX", affy::featureNames(ab), value = TRUE, invert = TRUE), as.integer(args[3])))
idx <- unlist(affy::indexProbes(ab, "both", ps))
real <- affy::intensity(ab)

for (i in seq_along(src)) {
  tmp <- tempfile(fileext = ".CEL")
  system2("gzip", c("-dc", src[i]), stdout = tmp)
  h <- affxparser::readCelHeader(tmp)
  out <- file.path(args[2], sub("\\.gz$", "", basename(src[i])))
  affxparser::createCel(out, h, overwrite = TRUE)
  int <- 50 + (seq_len(h$total) %% 97)
  int[idx] <- real[idx, i]
  affxparser::updateCel(out, indices = seq_len(h$total), intensities = int)
  system2("gzip", c("-nf9", out))
}

# Check the kept intensities read back unchanged
check <- affy::intensity(affy::ReadAffy(filenames = list.files(args[2], "\\.CEL\\.gz$", full.names = TRUE)))
stopifnot(isTRUE(all.equal(unname(check[idx, ]), unname(real[idx, ]), tolerance = 1e-6)))
writeLines(ps, file.path(args[2], "..", "affy_probesets.txt"))
