#!/usr/bin/env bash
# Example commands. Edit paths before running.

# R examples:
# Rscript -e 'source("R/00_install_packages.R")'
# Rscript -e 'source("R/01_scRNA_Seurat_QC_Clustering.R")'
# Rscript -e 'source("R/02_scRNA_Integration_Annotation_DEG.R")'
# Rscript -e 'source("R/03_spatial_Seurat_Visium.R")'
# Rscript -e 'source("R/04_pseudobulk_and_enrichment.R")'

# Python examples:
# python Python/01_scRNA_scanpy_qc_clustering.py \
#   --input data/scRNA/Control_1/filtered_feature_bc_matrix \
#   --output results/python_scanpy_control1 \
#   --sample-id Control_1

# python Python/02_scRNA_scanpy_integration_annotation_deg.py \
#   --sample-sheet metadata/sc_sample_sheet.csv \
#   --output results/python_scanpy_integrated

# python Python/03_spatial_scanpy_squidpy_visium.py \
#   --input data/spatial/Tumor_Visium_1 \
#   --output results/python_spatial_tumor1 \
#   --sample-id Tumor_Visium_1
