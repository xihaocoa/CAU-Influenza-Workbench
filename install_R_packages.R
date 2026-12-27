#!/usr/bin/env Rscript
# One-click installer for R packages required by H5_Unified_Analysis_Pipeline
# Modules covered:
#   - 01_phylogeny: ape, ggplot2, dplyr, tidyr, readr, scales, patchwork, ggtree, treeio, tidytree
#   - 04_antigenic_cartography: Racmacs, ape

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "ape", "ggplot2", "dplyr", "tidyr", "readr", "stringr",
  "scales", "patchwork", "RColorBrewer", "optparse", "jsonlite", "svglite",
  "Racmacs", "BiocManager"
)
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing CRAN package: ", p)
    install.packages(p)
  }
}

bioc_pkgs <- c("ggtree", "treeio", "tidytree")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing Bioconductor package: ", p)
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

cat("\n[OK] All required R packages checked/installed.\n")
