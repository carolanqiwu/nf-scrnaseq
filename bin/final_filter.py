#!/usr/bin/env python
"""Final per-sample cell and gene filter, run after scran normalization.

Cells are removed if they have too few genes, are flagged doublets, or are
mitochondrial outliers (above median + n MADs AND above an absolute percentage;
same rule as outlier_filter.py). Genes seen in too few remaining cells are then
removed. The median and MAD use all cells in the input file.
"""
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import median_abs_deviation

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("input_h5ad", help="scran-normalized h5ad of one sample.")
parser.add_argument("output_h5ad", help="Filtered h5ad.")
parser.add_argument("summary_csv", help="Cells and genes removed at each filter.")
parser.add_argument("--name", required=True, help="Sample name.")
parser.add_argument("--min_genes", type=int, default=200)
parser.add_argument("--min_cells", type=int, default=3)
parser.add_argument("--mito_nmads", type=float, default=2.5)
parser.add_argument("--mito_min_pct", type=float, default=8)
args = parser.parse_args()

adata = sc.read_h5ad(args.input_h5ad)
n_cells, n_genes = adata.shape

few_genes = np.asarray((adata.X > 0).sum(axis=1)).ravel() < args.min_genes
doublet = adata.obs["doublet"].astype(bool).to_numpy()
mito = adata.obs["pct_counts_mito"].to_numpy()
mito_cutoff = np.median(mito) + args.mito_nmads * median_abs_deviation(mito)
high_mito = (mito > mito_cutoff) & (mito > args.mito_min_pct)

adata = adata[~(few_genes | doublet | high_mito)].copy()
sc.pp.filter_genes(adata, min_cells=args.min_cells)
adata.write_h5ad(args.output_h5ad)

summary = pd.DataFrame(
    [
        {
            "sample": args.name,
            "cells_in": n_cells,
            "few_genes": few_genes.sum(),
            "doublet": doublet.sum(),
            "high_mito": high_mito.sum(),
            "mito_mad_cutoff": round(mito_cutoff, 3),
            "cells_kept": adata.n_obs,
            "genes_in": n_genes,
            "genes_kept": adata.n_vars,
        }
    ]
)
summary.to_csv(args.summary_csv, index=False)
print(summary.T.to_string())
