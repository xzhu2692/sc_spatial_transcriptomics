# ============================================================
# Common utility functions for scRNA-seq and spatial analysis
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
  library(dplyr)
})

create_dir <- function(path) {
  # Create a directory if it does not exist.
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

save_ggplot <- function(plot_obj, filename, width = 8, height = 6, dpi = 300) {
  # Save ggplot object with consistent settings.
  ggsave(filename = filename, plot = plot_obj, width = width, height = height, dpi = dpi)
}

detect_mito_pattern <- function(species = "human") {
  # Return mitochondrial gene prefix according to species.
  # Human genes usually start with "MT-"; mouse genes often start with "mt-".
  if (tolower(species) %in% c("human", "homo sapiens", "hs")) {
    return("^MT-")
  } else if (tolower(species) %in% c("mouse", "mus musculus", "mm")) {
    return("^mt-")
  } else {
    return("^MT-|^mt-")
  }
}

read_10x_as_seurat <- function(sample_id, path, min_cells = 3, min_features = 200) {
  # Read a 10x Genomics matrix folder and create a Seurat object.
  counts <- Read10X(data.dir = path)
  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = min_cells,
    min.features = min_features
  )
  obj$sample_id <- sample_id
  return(obj)
}

add_basic_qc <- function(obj, species = "human") {
  # Add mitochondrial percentage and basic QC metrics.
  mito_pattern <- detect_mito_pattern(species)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = mito_pattern)
  return(obj)
}

plot_qc_violin <- function(obj, output_dir, prefix = "QC") {
  # Generate standard QC violin plots.
  create_dir(output_dir)
  p <- VlnPlot(
    obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3,
    pt.size = 0.1
  )
  save_ggplot(p, file.path(output_dir, paste0(prefix, "_violin_QC.png")), width = 12, height = 5)
}

plot_qc_scatter <- function(obj, output_dir, prefix = "QC") {
  # Generate standard QC scatter plots.
  create_dir(output_dir)
  p1 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
  p2 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  p <- p1 + p2
  save_ggplot(p, file.path(output_dir, paste0(prefix, "_scatter_QC.png")), width = 12, height = 5)
}

standard_seurat_workflow <- function(obj, n_pcs = 30, resolution = 0.5) {
  # Run normalization, variable feature selection, scaling, PCA, UMAP, neighbors, and clustering.
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
  obj <- ScaleData(obj, features = rownames(obj))
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = n_pcs)
  obj <- FindNeighbors(obj, dims = 1:n_pcs)
  obj <- FindClusters(obj, resolution = resolution)
  obj <- RunUMAP(obj, dims = 1:n_pcs)
  return(obj)
}

save_cluster_plots <- function(obj, output_dir, prefix = "seurat") {
  # Save UMAP plots colored by cluster and sample.
  create_dir(output_dir)
  p1 <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
    ggtitle("Clusters")
  save_ggplot(p1, file.path(output_dir, paste0(prefix, "_umap_clusters.png")), width = 7, height = 6)

  if ("sample_id" %in% colnames(obj@meta.data)) {
    p2 <- DimPlot(obj, reduction = "umap", group.by = "sample_id") +
      ggtitle("Samples")
    save_ggplot(p2, file.path(output_dir, paste0(prefix, "_umap_samples.png")), width = 7, height = 6)
  }

  if ("group" %in% colnames(obj@meta.data)) {
    p3 <- DimPlot(obj, reduction = "umap", group.by = "group") +
      ggtitle("Groups")
    save_ggplot(p3, file.path(output_dir, paste0(prefix, "_umap_groups.png")), width = 7, height = 6)
  }
}

save_marker_table <- function(obj, output_dir, prefix = "seurat", only_pos = TRUE) {
  # Identify cluster marker genes and save the marker table.
  create_dir(output_dir)
  markers <- FindAllMarkers(
    obj,
    only.pos = only_pos,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )
  write.csv(markers, file.path(output_dir, paste0(prefix, "_cluster_markers.csv")), row.names = FALSE)
  return(markers)
}
