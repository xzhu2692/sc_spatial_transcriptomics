# ============================================================
# Single-cell integration, annotation, and differential expression
# Tools:
# - Seurat integration / Harmony integration
# - SingleR automatic annotation
# - Cluster markers and group differential expression
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(harmony)
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
})

source("R/utils_common.R")

# ---------------------------
# User parameters
# ---------------------------

input_rds <- "results/R_scRNA_Seurat_QC/combined_seurat_qc_clustered.rds"
output_dir <- "results/R_scRNA_Integration_Annotation_DEG"
species <- "human"

batch_column <- "sample_id"
group_column <- "group"

n_pcs <- 30
resolution <- 0.5

ident_1 <- "Case"
ident_2 <- "Control"

create_dir(output_dir)

# ---------------------------
# Load object
# ---------------------------

obj <- readRDS(input_rds)

# ---------------------------
# Harmony batch correction
# ---------------------------
# Harmony is useful when multiple samples or batches are present.
# If batch effects are weak, you can use the standard PCA reduction instead.

if (batch_column %in% colnames(obj@meta.data)) {
  obj <- RunHarmony(
    object = obj,
    group.by.vars = batch_column,
    reduction = "pca",
    dims.use = 1:n_pcs
  )
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs)
  obj <- FindClusters(obj, resolution = resolution)
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs, reduction.name = "umap_harmony")

  p <- DimPlot(obj, reduction = "umap_harmony", group.by = "seurat_clusters", label = TRUE) +
    ggtitle("Harmony-integrated clusters")
  save_ggplot(p, file.path(output_dir, "harmony_umap_clusters.png"), width = 7, height = 6)

  p_batch <- DimPlot(obj, reduction = "umap_harmony", group.by = batch_column) +
    ggtitle("Batch distribution after Harmony")
  save_ggplot(p_batch, file.path(output_dir, "harmony_umap_batch.png"), width = 7, height = 6)
}

# ---------------------------
# Automatic cell type annotation with SingleR
# ---------------------------
# HumanPrimaryCellAtlasData is a general reference for human data.
# MouseRNAseqData can be used for mouse data.

sce <- as.SingleCellExperiment(obj)

if (tolower(species) %in% c("human", "homo sapiens", "hs")) {
  ref <- celldex::HumanPrimaryCellAtlasData()
} else {
  ref <- celldex::MouseRNAseqData()
}

pred <- SingleR(
  test = sce,
  ref = ref,
  labels = ref$label.main
)

obj$SingleR_label <- pred$labels

p_anno <- DimPlot(
  obj,
  reduction = ifelse("umap_harmony" %in% Reductions(obj), "umap_harmony", "umap"),
  group.by = "SingleR_label",
  label = TRUE,
  repel = TRUE
) + ggtitle("SingleR annotation")

save_ggplot(p_anno, file.path(output_dir, "SingleR_annotation_umap.png"), width = 10, height = 7)

write.csv(
  data.frame(cell = rownames(pred), SingleR_label = pred$labels),
  file.path(output_dir, "SingleR_cell_annotation.csv"),
  row.names = FALSE
)

# ---------------------------
# Cluster-level marker genes
# ---------------------------

markers <- FindAllMarkers(
  obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.csv(markers, file.path(output_dir, "integrated_cluster_markers.csv"), row.names = FALSE)

# ---------------------------
# Group differential expression
# ---------------------------
# This analysis compares two groups if group metadata are available.
# For rigorous multi-sample studies, pseudobulk DE is recommended.

if (group_column %in% colnames(obj@meta.data)) {
  Idents(obj) <- obj[[group_column]][, 1]

  if (all(c(ident_1, ident_2) %in% levels(Idents(obj)))) {
    deg <- FindMarkers(
      obj,
      ident.1 = ident_1,
      ident.2 = ident_2,
      min.pct = 0.10,
      logfc.threshold = 0.25,
      test.use = "wilcox"
    )

    deg$gene <- rownames(deg)
    deg <- deg %>% arrange(p_val_adj)
    write.csv(deg, file.path(output_dir, paste0("DEG_", ident_1, "_vs_", ident_2, ".csv")), row.names = FALSE)

    # Volcano-style plot using ggplot2.
    deg$significant <- deg$p_val_adj < 0.05 & abs(deg$avg_log2FC) > 0.25
    p_volcano <- ggplot(deg, aes(x = avg_log2FC, y = -log10(p_val_adj + 1e-300), color = significant)) +
      geom_point(alpha = 0.6, size = 1) +
      theme_classic() +
      labs(
        title = paste0("Differential expression: ", ident_1, " vs ", ident_2),
        x = "Average log2 fold change",
        y = "-log10 adjusted P value"
      )
    save_ggplot(p_volcano, file.path(output_dir, paste0("volcano_", ident_1, "_vs_", ident_2, ".png")), width = 7, height = 6)
  } else {
    warning("The requested groups were not found in metadata. Skipping group-level DE.")
  }
}

# Save object.
saveRDS(obj, file.path(output_dir, "integrated_annotated_seurat.rds"))

message("Integration, annotation, and DE workflow finished.")
