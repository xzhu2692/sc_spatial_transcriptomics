# Single-Cell and Spatial Transcriptomics Analysis Workflow

This repository is a practical template for analyzing:

- Single-cell RNA-seq data
- Spatial transcriptomics data, especially 10x Genomics Visium
- Multi-sample integration
- Cell-type annotation
- Differential expression
- Pathway enrichment
- Spatial visualization
- Optional scVI-based batch correction
- Optional spatial neighborhood analysis with Squidpy

All comments in the code are written in English.

## Recommended folder structure

```text
project/
├── data/
│   ├── scRNA/
│   │   ├── sample1/filtered_feature_bc_matrix/
│   │   └── sample2/filtered_feature_bc_matrix/
│   └── spatial/
│       └── visium_sample/
│           ├── filtered_feature_bc_matrix.h5
│           ├── spatial/
│           └── tissue_positions*.csv
├── metadata/
│   ├── sc_sample_sheet.csv
│   └── spatial_sample_sheet.csv
├── results/
├── R/
├── Python/
└── configs/
```

## Example single-cell sample sheet

Save as `metadata/sc_sample_sheet.csv`.

```csv
sample_id,path,group,batch
Control_1,data/scRNA/Control_1/filtered_feature_bc_matrix,Control,Batch1
Control_2,data/scRNA/Control_2/filtered_feature_bc_matrix,Control,Batch1
Case_1,data/scRNA/Case_1/filtered_feature_bc_matrix,Case,Batch2
Case_2,data/scRNA/Case_2/filtered_feature_bc_matrix,Case,Batch2
```

## Example spatial sample sheet

Save as `metadata/spatial_sample_sheet.csv`.

```csv
sample_id,path,group
Tumor_Visium_1,data/spatial/Tumor_Visium_1,Tumor
```

## R workflows

### 1. Install packages

```r
source("R/00_install_packages.R")
```

### 2. Single-cell QC, normalization, clustering

Edit paths at the top of the script, then run:

```r
source("R/01_scRNA_Seurat_QC_Clustering.R")
```

### 3. Integration, annotation, differential expression

```r
source("R/02_scRNA_Integration_Annotation_DEG.R")
```

### 4. Spatial transcriptomics with Seurat

```r
source("R/03_spatial_Seurat_Visium.R")
```

### 5. Pseudobulk and enrichment analysis

```r
source("R/04_pseudobulk_and_enrichment.R")
```

## Python workflows

### 1. Install Python environment

Using conda:

```bash
bash Python/00_create_conda_env.sh
conda activate sc_spatial_env
```

Or using pip:

```bash
pip install -r Python/requirements.txt
```

### 2. Single-cell Scanpy workflow

```bash
python Python/01_scRNA_scanpy_qc_clustering.py \
  --input data/scRNA/Control_1/filtered_feature_bc_matrix \
  --output results/python_scanpy_control1 \
  --sample-id Control_1
```

### 3. Multi-sample Scanpy integration and DE

```bash
python Python/02_scRNA_scanpy_integration_annotation_deg.py \
  --sample-sheet metadata/sc_sample_sheet.csv \
  --output results/python_scanpy_integrated
```

### 4. Spatial transcriptomics with Scanpy and Squidpy

```bash
python Python/03_spatial_scanpy_squidpy_visium.py \
  --input data/spatial/Tumor_Visium_1 \
  --output results/python_spatial_tumor1 \
  --sample-id Tumor_Visium_1
```

### 5. Optional scVI integration

```bash
python Python/04_optional_scvi_integration.py \
  --h5ad results/python_scanpy_integrated/integrated_scanpy.h5ad \
  --output results/python_scvi
```

## Important notes

1. These scripts are templates and should be adapted to your dataset.
2. QC thresholds depend on tissue, species, sequencing depth, and platform.
3. Always inspect QC plots before filtering.
4. For human data, mitochondrial genes usually start with `MT-`; for mouse data, they often start with `mt-`.
5. Differential expression should be interpreted with biological replication. Pseudobulk methods are preferred when multiple biological replicates are available.
6. Spatial deconvolution can be performed with external tools such as RCTD, cell2location, Tangram, SPOTlight, or Seurat label transfer depending on your reference data and experimental design.
