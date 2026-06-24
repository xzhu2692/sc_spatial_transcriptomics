# ============================================================
# Spatial transcriptomics analysis with Seurat
# Platform: 10x Genomics Visium
# Steps:
# 1. Load Visium data
# 2. QC filtering
# 3. SCTransform normalization
# 4. Clustering and UMAP
# 5. Spatial feature visualization
# 6. Optional label transfer from a scRNA-seq reference
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

source("R/utils_common.R")

# ---------------------------
# User parameters
# ---------------------------

spatial_dir <- "data/spatial/Tumor_Visium_1"
sample_id <- "Tumor_Visium_1"
output_dir <- "results/R_spatial_Seurat_Visium"
species <- "human"

min_features <- 200
max_percent_mt <- 25

n_pcs <- 30
resolution <- 0.6

# Optional scRNA reference for label transfer.
# Set to NULL if no reference is available.
reference_rds <- "results/R_scRNA_Integration_Annotation_DEG/integrated_annotated_seurat.rds"
reference_label_column <- "SingleR_label"

create_dir(output_dir)

# ---------------------------
# Load Visium data
# ---------------------------

sp <- Load10X_Spatial(
  data.dir = spatial_dir,
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = sample_id
)

sp$sample_id <- sample_id
sp <- add_basic_qc(sp, species = species)

# ---------------------------
# QC plots and filtering
# ---------------------------

p_qc <- VlnPlot(sp, features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"), pt.size = 0.1, ncol = 3)
save_ggplot(p_qc, file.path(output_dir, "spatial_QC_violin.png"), width = 12, height = 5)

p_spatial_qc <- SpatialFeaturePlot(sp, features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"))
save_ggplot(p_spatial_qc, file.path(output_dir, "spatial_QC_feature_plots.png"), width = 14, height = 5)

sp <- subset(
  sp,
  subset = nFeature_Spatial >= min_features &
    percent.mt <= max_percent_mt
)

# ---------------------------
# Normalization and clustering
# ---------------------------

sp <- SCTransform(sp, assay = "Spatial", verbose = FALSE)
sp <- RunPCA(sp, assay = "SCT", npcs = n_pcs, verbose = FALSE)
sp <- FindNeighbors(sp, reduction = "pca", dims = 1:n_pcs)
sp <- FindClusters(sp, resolution = resolution)
sp <- RunUMAP(sp, reduction = "pca", dims = 1:n_pcs)

# ---------------------------
# Save cluster plots
# ---------------------------

p_umap <- DimPlot(sp, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("Spatial transcriptomics clusters")
save_ggplot(p_umap, file.path(output_dir, "spatial_umap_clusters.png"), width = 7, height = 6)

p_spatial_cluster <- SpatialDimPlot(sp, label = TRUE, label.size = 3) +
  ggtitle("Spatial clusters")
save_ggplot(p_spatial_cluster, file.path(output_dir, "spatial_clusters_on_tissue.png"), width = 8, height = 7)

# ---------------------------
# Spatial variable features
# ---------------------------
# Moran's I can be used to identify spatially variable genes.
# Seurat also supports FindSpatiallyVariableFeatures for spatial pattern discovery.

DefaultAssay(sp) <- "SCT"
sp <- FindSpatiallyVariableFeatures(
  sp,
  assay = "SCT",
  features = VariableFeatures(sp)[1:min(3000, length(VariableFeatures(sp)))],
  selection.method = "moransi"
)

spatial_genes <- SpatiallyVariableFeatures(sp, selection.method = "moransi")
write.csv(
  data.frame(gene = spatial_genes),
  file.path(output_dir, "spatially_variable_genes_moransi.csv"),
  row.names = FALSE
)

if (length(spatial_genes) > 0) {
  genes_to_plot <- head(spatial_genes, 6)
  p_svg <- SpatialFeaturePlot(sp, features = genes_to_plot, ncol = 3)
  save_ggplot(p_svg, file.path(output_dir, "top_spatially_variable_genes.png"), width = 12, height = 8)
}

# ---------------------------
# Cluster markers
# ---------------------------

markers <- FindAllMarkers(sp, assay = "SCT", only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file.path(output_dir, "spatial_cluster_markers.csv"), row.names = FALSE)

# ---------------------------
# Optional label transfer from scRNA-seq reference
# ---------------------------

if (!is.null(reference_rds) && file.exists(reference_rds)) {
  ref <- readRDS(reference_rds)

  if (reference_label_column %in% colnames(ref@meta.data)) {
    message("Running label transfer from scRNA-seq reference.")

    DefaultAssay(ref) <- "RNA"
    ref <- NormalizeData(ref, verbose = FALSE)
    ref <- FindVariableFeatures(ref, verbose = FALSE)

    anchors <- FindTransferAnchors(
      reference = ref,
      query = sp,
      normalization.method = "SCT",
      reference.assay = "RNA",
      query.assay = "SCT",
      dims = 1:n_pcs
    )

    predictions <- TransferData(
      anchorset = anchors,
      refdata = ref[[reference_label_column]][, 1],
      dims = 1:n_pcs
    )

    sp <- AddMetaData(sp, metadata = predictions)

    p_pred <- SpatialDimPlot(sp, group.by = "predicted.id", label = TRUE, label.size = 3) +
      ggtitle("Predicted cell-type labels")
    save_ggplot(p_pred, file.path(output_dir, "spatial_predicted_cell_types.png"), width = 9, height = 7)

    write.csv(sp@meta.data, file.path(output_dir, "spatial_metadata_with_predictions.csv"))
  } else {
    warning("Reference label column not found. Skipping label transfer.")
  }
}

# Save object.
saveRDS(sp, file.path(output_dir, "spatial_seurat_processed.rds"))

message("Spatial Seurat workflow finished.")
