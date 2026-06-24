# ============================================================
# Optional workflow: cell-cycle scoring and doublet detection
# Tools:
# - Seurat cell-cycle scoring
# - scDblFinder doublet detection
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(scDblFinder)
  library(SingleCellExperiment)
  library(tidyverse)
})

source("R/utils_common.R")

# ---------------------------
# User parameters
# ---------------------------

input_rds <- "results/R_scRNA_Seurat_QC/combined_seurat_qc_clustered.rds"
output_dir <- "results/R_cell_cycle_doublet"
species <- "human"

create_dir(output_dir)

obj <- readRDS(input_rds)

# ---------------------------
# Cell-cycle scoring
# ---------------------------
# Seurat provides built-in human cell-cycle marker lists.
# For mouse data, convert human gene symbols to mouse orthologs before using this section.

s_genes <- cc.genes$s.genes
g2m_genes <- cc.genes$g2m.genes

if (tolower(species) %in% c("mouse", "mus musculus", "mm")) {
  warning("Mouse data detected. Please convert cell-cycle genes to mouse symbols before scoring.")
}

obj <- CellCycleScoring(
  obj,
  s.features = s_genes,
  g2m.features = g2m_genes,
  set.ident = FALSE
)

p_cc <- DimPlot(obj, reduction = "umap", group.by = "Phase") +
  ggtitle("Cell-cycle phase")
save_ggplot(p_cc, file.path(output_dir, "cell_cycle_phase_umap.png"), width = 7, height = 6)

# ---------------------------
# Doublet detection
# ---------------------------

sce <- as.SingleCellExperiment(obj)
sce <- scDblFinder(sce)

obj$doublet_class <- sce$scDblFinder.class
obj$doublet_score <- sce$scDblFinder.score

p_doublet <- DimPlot(obj, reduction = "umap", group.by = "doublet_class") +
  ggtitle("Predicted doublets")
save_ggplot(p_doublet, file.path(output_dir, "doublet_prediction_umap.png"), width = 7, height = 6)

write.csv(obj@meta.data, file.path(output_dir, "metadata_with_cell_cycle_doublet.csv"))
saveRDS(obj, file.path(output_dir, "seurat_with_cell_cycle_doublet.rds"))

message("Cell-cycle scoring and doublet detection workflow finished.")
