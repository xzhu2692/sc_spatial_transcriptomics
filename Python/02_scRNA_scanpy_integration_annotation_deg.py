#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Multi-sample single-cell RNA-seq integration, annotation, and differential expression.

This script:
1. Reads a sample sheet
2. Loads multiple 10x datasets
3. Performs QC and normalization
4. Concatenates samples
5. Corrects batch effects using Harmony
6. Clusters cells
7. Performs marker detection and group differential expression

The script uses broad marker-gene rules for simple annotation.
For publication-grade annotation, combine:
- canonical marker genes
- reference-based annotation
- manual inspection
- biological context
"""

import argparse
from pathlib import Path
from typing import Dict, List

import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt


CANONICAL_MARKERS: Dict[str, List[str]] = {
    "T_cells": ["CD3D", "CD3E", "CD2"],
    "CD4_T_cells": ["CD4", "IL7R", "CCR7"],
    "CD8_T_cells": ["CD8A", "CD8B", "GZMK"],
    "NK_cells": ["NKG7", "GNLY", "KLRD1"],
    "B_cells": ["MS4A1", "CD79A", "CD79B"],
    "Plasma_cells": ["MZB1", "SDC1", "JCHAIN"],
    "Monocytes": ["LYZ", "S100A8", "S100A9"],
    "Macrophages": ["C1QA", "C1QB", "APOE"],
    "Dendritic_cells": ["FCER1A", "CLEC10A", "CST3"],
    "Endothelial_cells": ["PECAM1", "VWF", "KDR"],
    "Fibroblasts": ["COL1A1", "COL1A2", "DCN"],
    "Epithelial_cells": ["EPCAM", "KRT8", "KRT18"],
}


def parse_args():
    parser = argparse.ArgumentParser(description="Scanpy multi-sample integration workflow.")
    parser.add_argument("--sample-sheet", required=True, help="CSV file with columns: sample_id,path,group,batch.")
    parser.add_argument("--output", required=True, help="Output directory.")
    parser.add_argument("--species", default="human", choices=["human", "mouse", "auto"], help="Species.")
    parser.add_argument("--min-genes", type=int, default=200, help="Minimum genes per cell.")
    parser.add_argument("--max-genes", type=int, default=7500, help="Maximum genes per cell.")
    parser.add_argument("--max-mt", type=float, default=20.0, help="Maximum mitochondrial percentage.")
    parser.add_argument("--n-pcs", type=int, default=30, help="Number of principal components.")
    parser.add_argument("--resolution", type=float, default=0.5, help="Leiden clustering resolution.")
    parser.add_argument("--group-column", default="group", help="Metadata column used for group DE.")
    parser.add_argument("--case", default="Case", help="Case group name.")
    parser.add_argument("--control", default="Control", help="Control group name.")
    return parser.parse_args()


def read_10x(input_path: str):
    """Read 10x data from a folder or H5 file."""
    input_path = Path(input_path)
    if input_path.is_file() and input_path.suffix in [".h5", ".hdf5"]:
        adata = sc.read_10x_h5(str(input_path))
    else:
        adata = sc.read_10x_mtx(str(input_path), var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    return adata


def add_mito_qc(adata, species: str):
    """Add mitochondrial QC metrics."""
    if species == "human":
        adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    elif species == "mouse":
        adata.var["mt"] = adata.var_names.str.startswith("mt-")
    else:
        adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-") | adata.var_names.str.startswith("mt-")

    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    return adata


def preprocess_one_sample(adata, min_genes: int, max_genes: int, max_mt: float):
    """Filter, normalize, and log-transform one sample."""
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=3)

    adata = adata[
        (adata.obs["n_genes_by_counts"] <= max_genes) &
        (adata.obs["pct_counts_mt"] <= max_mt),
        :
    ].copy()

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def score_marker_sets(adata, markers: Dict[str, List[str]]):
    """Score cells using canonical marker gene sets."""
    for cell_type, genes in markers.items():
        genes_present = [g for g in genes if g in adata.var_names]
        if len(genes_present) >= 2:
            sc.tl.score_genes(adata, gene_list=genes_present, score_name=f"{cell_type}_score")
    return adata


def assign_cell_type_by_marker_score(adata):
    """Assign a simple cell-type label based on the highest marker score."""
    score_cols = [c for c in adata.obs.columns if c.endswith("_score")]
    if len(score_cols) == 0:
        adata.obs["marker_cell_type"] = "Unknown"
        return adata

    score_matrix = adata.obs[score_cols].copy()
    best = score_matrix.idxmax(axis=1).str.replace("_score", "", regex=False)
    adata.obs["marker_cell_type"] = best
    return adata


def main():
    args = parse_args()
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 2
    sc.settings.figdir = str(output_dir)

    sample_sheet = pd.read_csv(args.sample_sheet)

    required_cols = {"sample_id", "path"}
    missing_cols = required_cols - set(sample_sheet.columns)
    if missing_cols:
        raise ValueError(f"Missing columns in sample sheet: {missing_cols}")

    adata_list = []

    for _, row in sample_sheet.iterrows():
        sample_id = str(row["sample_id"])
        print(f"Reading sample: {sample_id}")

        adata = read_10x(row["path"])
        adata.obs["sample_id"] = sample_id

        for col in sample_sheet.columns:
            if col != "path":
                adata.obs[col] = row[col]

        adata = add_mito_qc(adata, args.species)
        adata = preprocess_one_sample(adata, args.min_genes, args.max_genes, args.max_mt)

        # Make cell names unique across samples.
        adata.obs_names = [f"{sample_id}_{x}" for x in adata.obs_names]
        adata_list.append(adata)

    # Concatenate datasets.
    adata = sc.concat(adata_list, join="outer", label="dataset", keys=sample_sheet["sample_id"].astype(str).tolist())
    adata.var_names_make_unique()

    # Select highly variable genes across batches.
    batch_key = "batch" if "batch" in adata.obs.columns else "sample_id"
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=3000,
        flavor="seurat",
        batch_key=batch_key,
        subset=True
    )

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=args.n_pcs)

    # Harmony batch correction.
    ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, batch_key)
    adata.obsm["X_pca_harmony"] = ho.Z_corr.T

    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15, n_pcs=args.n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden")

    sc.pl.umap(adata, color=["leiden", "sample_id", batch_key], show=False)
    plt.savefig(output_dir / "integrated_umap_clusters_samples_batches.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Marker-based broad annotation.
    adata = score_marker_sets(adata, CANONICAL_MARKERS)
    adata = assign_cell_type_by_marker_score(adata)

    sc.pl.umap(adata, color=["marker_cell_type"], legend_loc="right margin", show=False)
    plt.savefig(output_dir / "umap_marker_cell_type_annotation.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Cluster markers.
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.to_csv(output_dir / "integrated_cluster_markers.csv", index=False)

    # Group differential expression.
    if args.group_column in adata.obs.columns:
        groups = set(adata.obs[args.group_column].astype(str))
        if args.case in groups and args.control in groups:
            adata.obs[args.group_column] = adata.obs[args.group_column].astype(str)
            sc.tl.rank_genes_groups(
                adata,
                groupby=args.group_column,
                groups=[args.case],
                reference=args.control,
                method="wilcoxon"
            )
            deg = sc.get.rank_genes_groups_df(adata, group=args.case)
            deg.to_csv(output_dir / f"DEG_{args.case}_vs_{args.control}.csv", index=False)
        else:
            print("Requested case/control groups were not found. Skipping group DE.")

    adata.write_h5ad(output_dir / "integrated_scanpy.h5ad")
    adata.obs.to_csv(output_dir / "integrated_cell_metadata.csv")
    adata.var.to_csv(output_dir / "integrated_gene_metadata.csv")

    print("Scanpy integration, annotation, and DE workflow finished.")


if __name__ == "__main__":
    main()
