# ============================================================
# Install packages for single-cell and spatial transcriptomics
# Author: Template generated for scRNA-seq and spatial workflows
# Comments: English
# ============================================================

# This script installs common R packages used in the workflows.
# Run this file once before running the analysis scripts.

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "Seurat",
  "SeuratObject",
  "tidyverse",
  "patchwork",
  "ggplot2",
  "cowplot",
  "Matrix",
  "data.table",
  "future",
  "future.apply",
  "remotes",
  "pheatmap",
  "RColorBrewer",
  "viridis",
  "harmony",
  "clustree"
)

bioc_packages <- c(
  "SingleR",
  "celldex",
  "scDblFinder",
  "SingleCellExperiment",
  "scran",
  "scater",
  "clusterProfiler",
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "limma",
  "edgeR",
  "DESeq2",
  "EnhancedVolcano"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in cran_packages) {
  install_if_missing(pkg)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# Optional packages.
# Uncomment these lines if you need additional spatial deconvolution tools.
# remotes::install_github("xuranw/MuSiC")
# remotes::install_github("dmcable/spacexr")  # RCTD package

message("Package installation finished.")
