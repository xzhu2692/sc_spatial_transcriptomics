#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Pseudobulk differential expression template in Python.

This script aggregates single-cell counts by sample and cell type.
It writes pseudobulk count matrices that can be analyzed by DESeq2/edgeR in R.

Why pseudobulk?
- Cell-level Wilcoxon tests can inflate significance when biological replicates exist.
- Pseudobulk respects sample-level replication and is preferred for many case-control studies.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def parse_args():
    parser = argparse.ArgumentParser(description="Create pseudobulk matrices from AnnData.")
    parser.add_argument("--h5ad", required=True, help="Input AnnData .h5ad file.")
    parser.add_argument("--output", required=True, help="Output directory.")
    parser.add_argument("--sample-column", default="sample_id", help="Sample ID column.")
    parser.add_argument("--celltype-column", default="marker_cell_type", help="Cell-type column.")
    parser.add_argument("--group-column", default="group", help="Group column.")
    parser.add_argument("--layer", default="counts", help="Layer containing raw counts.")
    return parser.parse_args()


def matrix_to_dataframe(X, genes):
    """Convert sparse or dense matrix to a pandas DataFrame."""
    if sparse.issparse(X):
        X = X.toarray()
    return pd.DataFrame(X, columns=genes)


def main():
    args = parse_args()
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)

    required = [args.sample_column, args.celltype_column, args.group_column]
    for col in required:
        if col not in adata.obs.columns:
            raise ValueError(f"Required column {col} was not found in adata.obs.")

    if args.layer not in adata.layers:
        raise ValueError(f"Layer {args.layer} was not found. Raw counts are required.")

    genes = adata.var_names.to_list()
    meta = adata.obs.copy()

    pseudobulk_meta = []
    pseudobulk_matrices = {}

    for cell_type in sorted(meta[args.celltype_column].dropna().unique()):
        idx_ct = meta[args.celltype_column] == cell_type
        sub_meta = meta.loc[idx_ct]

        rows = []
        sample_ids = []

        for sample_id in sorted(sub_meta[args.sample_column].dropna().unique()):
            idx = idx_ct & (meta[args.sample_column] == sample_id)
            cell_indices = np.where(idx.values)[0]

            if len(cell_indices) == 0:
                continue

            X = adata.layers[args.layer][cell_indices, :]
            summed = np.asarray(X.sum(axis=0)).ravel()
            rows.append(summed)
            sample_ids.append(sample_id)

            group_value = sub_meta.loc[sub_meta[args.sample_column] == sample_id, args.group_column].iloc[0]
            pseudobulk_meta.append({
                "sample_id": sample_id,
                "cell_type": cell_type,
                "group": group_value,
                "n_cells": len(cell_indices)
            })

        if len(rows) > 0:
            count_df = pd.DataFrame(rows, index=sample_ids, columns=genes)
            safe_ct = "".join([c if c.isalnum() else "_" for c in str(cell_type)])
            count_df.to_csv(output_dir / f"pseudobulk_counts_{safe_ct}.csv")
            pseudobulk_matrices[cell_type] = count_df

    pd.DataFrame(pseudobulk_meta).to_csv(output_dir / "pseudobulk_metadata.csv", index=False)

    print("Pseudobulk count matrices were written.")
    print("Use DESeq2 or edgeR in R for statistical testing.")


if __name__ == "__main__":
    main()
