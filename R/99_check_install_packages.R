#!/usr/bin/env Rscript

# Run interactively if the DESeq2 workflow reports missing packages.
# It installs only missing packages into the active R library.

cran_pkgs <- c("data.table", "ggplot2", "msigdbr", "readxl")
bioc_pkgs <- c("DESeq2", "fgsea")

missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (length(missing_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

cat("Package check complete.\n")
for (p in c(cran_pkgs, bioc_pkgs)) {
  cat(p, ": ", requireNamespace(p, quietly = TRUE), "\n", sep = "")
}
