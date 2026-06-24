# ============================================================
# Single-cell RNA-seq analysis with Seurat
# Steps:
# 1. Read multiple 10x samples
# 2. Compute QC metrics
# 3. Filter low-quality cells
# 4. Normalize, cluster, and visualize
# 5. Identify marker genes
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(future)
})

source("R/utils_common.R")

# ---------------------------
# User parameters
# ---------------------------

sample_sheet_file <- "metadata/sc_sample_sheet.csv"
output_dir <- "results/R_scRNA_Seurat_QC"
species <- "human"

min_cells <- 3
min_features <- 200
max_features <- 7500
max_percent_mt <- 20

n_pcs <- 30
resolution <- 0.5

# Increase the maximum allowed object size for large datasets.
options(future.globals.maxSize = 20 * 1024^3)
plan("multisession", workers = 4)

create_dir(output_dir)

# ---------------------------
# Read sample sheet
# ---------------------------

sample_sheet <- read.csv(sample_sheet_file, stringsAsFactors = FALSE)

required_cols <- c("sample_id", "path")
missing_cols <- setdiff(required_cols, colnames(sample_sheet))
if (length(missing_cols) > 0) {
  stop("Missing required columns in sample sheet: ", paste(missing_cols, collapse = ", "))
}

# ---------------------------
# Load samples
# ---------------------------

seurat_list <- list()

for (i in seq_len(nrow(sample_sheet))) {
  sid <- sample_sheet$sample_id[i]
  spath <- sample_sheet$path[i]

  message("Reading sample: ", sid)
  obj <- read_10x_as_seurat(
    sample_id = sid,
    path = spath,
    min_cells = min_cells,
    min_features = min_features
  )

  obj <- add_basic_qc(obj, species = species)

  # Add all metadata columns from sample sheet to each cell.
  for (col in colnames(sample_sheet)) {
    if (col != "path") {
      obj[[col]] <- sample_sheet[[col]][i]
    }
  }

  plot_qc_violin(obj, file.path(output_dir, "QC_before_filtering"), prefix = sid)
  plot_qc_scatter(obj, file.path(output_dir, "QC_before_filtering"), prefix = sid)

  # Filter cells based on gene number and mitochondrial percentage.
  obj <- subset(
    obj,
    subset = nFeature_RNA >= min_features &
      nFeature_RNA <= max_features &
      percent.mt <= max_percent_mt
  )

  plot_qc_violin(obj, file.path(output_dir, "QC_after_filtering"), prefix = sid)

  seurat_list[[sid]] <- obj
}

# ---------------------------
# Merge samples
# ---------------------------

if (length(seurat_list) == 1) {
  combined <- seurat_list[[1]]
} else {
  combined <- merge(
    x = seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = names(seurat_list),
    project = "scRNA_combined"
  )
}

# ---------------------------
# Standard Seurat workflow
# ---------------------------

combined <- standard_seurat_workflow(
  combined,
  n_pcs = n_pcs,
  resolution = resolution
)

# ---------------------------
# Save plots and markers
# ---------------------------

save_cluster_plots(combined, output_dir, prefix = "combined")
markers <- save_marker_table(combined, output_dir, prefix = "combined", only_pos = TRUE)

# Save common marker gene heatmap.
top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

if (nrow(top_markers) > 0) {
  p_heat <- DoHeatmap(combined, features = unique(top_markers$gene), group.by = "seurat_clusters") +
    NoLegend()
  save_ggplot(p_heat, file.path(output_dir, "combined_top10_marker_heatmap.png"), width = 12, height = 10)
}

# Save object for downstream analysis.
saveRDS(combined, file.path(output_dir, "combined_seurat_qc_clustered.rds"))

message("Single-cell Seurat QC and clustering workflow finished.")
