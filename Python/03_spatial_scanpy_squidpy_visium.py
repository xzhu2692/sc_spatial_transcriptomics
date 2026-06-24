#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Spatial transcriptomics workflow with Scanpy and Squidpy.

Main steps:
1. Read 10x Genomics Visium data
2. Calculate QC metrics
3. Filter spots
4. Normalize, cluster, and visualize
5. Plot spatial gene expression
6. Identify spatially variable genes with Moran's I
7. Run neighborhood enrichment analysis
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser(description="Spatial transcriptomics workflow for 10x Visium.")
    parser.add_argument("--input", required=True, help="Path to Visium sample folder.")
    parser.add_argument("--output", required=True, help="Output directory.")
    parser.add_argument("--sample-id", default="Visium_sample", help="Sample ID.")
    parser.add_argument("--species", default="human", choices=["human", "mouse", "auto"], help="Species.")
    parser.add_argument("--min-genes", type=int, default=200, help="Minimum genes per spot.")
    parser.add_argument("--max-mt", type=float, default=25.0, help="Maximum mitochondrial percentage per spot.")
    parser.add_argument("--n-pcs", type=int, default=30, help="Number of principal components.")
    parser.add_argument("--resolution", type=float, default=0.6, help="Leiden clustering resolution.")
    parser.add_argument("--genes", default="MKI67,EPCAM,PECAM1,COL1A1,PTPRC", help="Comma-separated genes to plot.")
    return parser.parse_args()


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


def main():
    args = parse_args()
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 2
    sc.settings.figdir = str(output_dir)

    # Read 10x Visium data.
    adata = sc.read_visium(path=args.input)
    adata.var_names_make_unique()
    adata.obs["sample_id"] = args.sample_id

    adata = add_mito_qc(adata, args.species)

    # Save QC plots.
    sc.pl.violin(
        adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.4,
        multi_panel=True,
        show=False
    )
    plt.savefig(output_dir / "spatial_qc_violin.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Filter low-quality spots.
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    adata = adata[adata.obs["pct_counts_mt"] <= args.max_mt, :].copy()

    # Store raw counts.
    adata.layers["counts"] = adata.X.copy()

    # Normalize and cluster.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat", subset=True)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=args.n_pcs)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=args.n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden")

    # UMAP plot.
    sc.pl.umap(adata, color=["leiden"], show=False)
    plt.savefig(output_dir / "spatial_umap_clusters.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Spatial cluster plot.
    sc.pl.spatial(adata, color="leiden", spot_size=1.2, show=False)
    plt.savefig(output_dir / "spatial_clusters_on_tissue.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Spatial gene expression plots.
    genes_to_plot = [g.strip() for g in args.genes.split(",") if g.strip() in adata.var_names]
    if len(genes_to_plot) > 0:
        sc.pl.spatial(adata, color=genes_to_plot, spot_size=1.2, show=False)
        plt.savefig(output_dir / "spatial_selected_gene_expression.png", dpi=300, bbox_inches="tight")
        plt.close()

    # Spatial neighbors and Moran's I.
    sq.gr.spatial_neighbors(adata, coord_type="grid")
    sq.gr.spatial_autocorr(
        adata,
        mode="moran",
        genes=adata.var_names[:min(3000, adata.n_vars)],
        n_perms=100,
        n_jobs=1
    )

    if "moranI" in adata.uns:
        moran = adata.uns["moranI"].copy()
        moran.to_csv(output_dir / "spatial_moransI_genes.csv")

        top_genes = moran.sort_values("I", ascending=False).head(6).index.tolist()
        top_genes = [g for g in top_genes if g in adata.raw.var_names or g in adata.var_names]
        if len(top_genes) > 0:
            sc.pl.spatial(adata, color=top_genes, spot_size=1.2, show=False)
            plt.savefig(output_dir / "top_moransI_spatial_genes.png", dpi=300, bbox_inches="tight")
            plt.close()

    # Neighborhood enrichment by cluster.
    sq.gr.nhood_enrichment(adata, cluster_key="leiden")
    sq.pl.nhood_enrichment(adata, cluster_key="leiden", show=False)
    plt.savefig(output_dir / "spatial_neighborhood_enrichment.png", dpi=300, bbox_inches="tight")
    plt.close()

    # Cluster markers.
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.to_csv(output_dir / "spatial_cluster_markers_scanpy.csv", index=False)

    adata.write_h5ad(output_dir / "spatial_scanpy_squidpy_processed.h5ad")
    adata.obs.to_csv(output_dir / "spatial_spot_metadata.csv")
    adata.var.to_csv(output_dir / "spatial_gene_metadata.csv")

    print("Spatial Scanpy/Squidpy workflow finished.")


if __name__ == "__main__":
    main()
