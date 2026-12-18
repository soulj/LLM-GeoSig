# Configure BioCManager to use Posit Package Manager:
options(BioC_mirror = "https://packagemanager.posit.co/bioconductor/2026-02-01")
options(BIOCONDUCTOR_CONFIG_FILE = "https://packagemanager.posit.co/bioconductor/2026-02-01/config.yaml")

# Set the Bioconductor version
Sys.setenv("R_BIOC_VERSION" = "3.22")

# Configure a CRAN snapshot compatible with Bioconductor 3.22:
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/noble/2026-02-01"))


install.packages("BiocManager")

# Read the libraries needed
packagesToInstall <- read.delim("install/packagesToInstall.txt", header=FALSE,
                                stringsAsFactors = FALSE)[, 1]

# Second pass catches packages whose dependency failed the first time
for (pass in 1:2) {
  missing <- setdiff(packagesToInstall, rownames(installed.packages()))
  if (length(missing) > 0) BiocManager::install(missing, ask = FALSE)
}

# Fail the build rather than ship an image without a package
missing <- setdiff(packagesToInstall, rownames(installed.packages()))
if (length(missing) > 0) stop("Not installed: ", paste(missing, collapse = ", "))
