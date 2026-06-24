#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Single-cell RNA-seq workflow with Scanpy.

Main steps:
1. Read 10x Genomics data
2. Calculate QC metrics
3. Filter cells and genes
4. Normalize and log-transform
5. Select highly variable genes
6. Run PCA, neighbors, UMAP, and Leiden clustering
7. Identify cluster marker genes
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser(description="Single-cell RNA-seq Scanpy QC and clustering workflow.")
    parser.add_argument("--input", required=True, help="Path to 10x filtered_feature_bc_matrix folder or .h5 file.")
    parser.add_argument("--output", required=True, help="Output directory.")
    parser.add_argument("--sample-id", default="sample1", help="Sample ID.")
    parser.add_argument("--species", default="human", choices=["human", "mouse", "auto"], help="Species.")
    parser.add_argument("--min-genes", type=int, default=200, help="Minimum genes per cell.")
    parser.add_argument("--max-genes", type=int, default=7500, help="Maximum genes per cell.")
    parser.add_argument("--max-mt", type=float, default=20.0, help="Maximum mitochondrial percentage.")
    parser.add_argument("--n-pcs", type=int, default=30, help="Number of principal components.")
    parser.add_argument("--resolution", type=float, default=0.5, help="Leiden clustering resolution.")
    return parser.parse_args()


def read_10x(input_path: str):
    """Read 10x data from a folder or an H5 file."""
    input_path = Path(input_path)
    if input_path.is_file() and input_path.suffix in [".h5", ".hdf5"]:
        adata = sc.read_10x_h5(str(input_path))
    else:
        adata = sc.read_10x_mtx(str(input_path), var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    return adata


def add_mito_qc(adata, species: str):
    """Add mitochondrial gene flag and calculate QC metrics."""
    if species == "human":
        adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    elif species == "mouse":
        adata.var["mt"] = adata.var_names.str.startswith("mt-")
    else:
        adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-") | adata.var_names.str.startswith("mt-")

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True
    )
    return adata


def save_qc_plots(adata, output_dir: Path, prefix: str):
    """Save basic QC plots."""
    output_dir.mkdir(parents=True, exist_ok=True)

    sc.pl.violin(
        adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.4,
        multi_panel=True,
        show=False
    )
    plt.savefig(output_dir / f"{prefix}_qc_violin.png", dpi=300, bbox_inches="tight")
    plt.close()

    sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", show=False)
    plt.savefig(output_dir / f"{prefix}_qc_counts_vs_mt.png", dpi=300, bbox_inches="tight")
    plt.close()

    sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", show=False)
    plt.savefig(output_dir / f"{prefix}_qc_counts_vs_genes.png", dpi=300, bbox_inches="tight")
    plt.close()


def main():
    args = parse_args()
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 2
    sc.settings.figdir = str(output_dir)

    adata = read_10x(args.input)
    adata.obs["sample_id"] = args.sample_id

    adata = add_mito_qc(adata, args.species)
    save_qc_plots(adata, output_dir, args.sample_id + "_before_filter")

    # Filter genes and cells.
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=3)

    adata = adata[
        (adata.obs["n_genes_by_counts"] <= args.max_genes) &
        (adata.obs["pct_counts_mt"] <= args.max_mt),
        :
    ].copy()

    save_qc_plots(adata, output_dir, args.sample_id + "_after_filter")

    # Store raw counts before normalization.
    adata.layers["counts"] = adata.X.copy()

    # Normalize and log-transform.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    # Select highly variable genes.
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=3000,
        flavor="seurat",
        subset=True
    )

    # Scale and reduce dimensions.
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=args.n_pcs)

    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=args.n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden")

    # Save UMAP plots.
    sc.pl.umap(adata, color=["leiden", "sample_id"], show=False)
    plt.savefig(output_dir / "umap_clusters_sample.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Identify cluster markers.
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.to_csv(output_dir / "cluster_markers_scanpy.csv", index=False)

    sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False, show=False)
    plt.savefig(output_dir / "top_cluster_markers.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Save processed object.
    adata.write_h5ad(output_dir / "scanpy_qc_clustered.h5ad")
    adata.obs.to_csv(output_dir / "cell_metadata.csv")
    adata.var.to_csv(output_dir / "gene_metadata.csv")

    print("Scanpy QC and clustering workflow finished.")


if __name__ == "__main__":
    main()
