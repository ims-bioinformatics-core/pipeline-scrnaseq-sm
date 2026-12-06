#!/usr/bin/env python3
"""CELLxGENE-ready h5ad from the pipeline's clustered AnnData plus the cell-type annotation.

Opens in the CELLxGENE explorer (`cellxgene launch cellxgene.h5ad`, pip install cellxgene):
  X       log-normalised expression (from adata_clustered.h5ad), stored as CSC so that colouring
          by a gene (one column) is fast; the raw-count layer is left out to halve the file
  obs     cell type, subcluster, Leiden clusters, sample, metadata and QC values
  obsm    X_umap (the pipeline's integrated UMAP)
  var     gene symbols (unique) with Ensembl ids in gene_ids

Only the needed parts of the input are read (not layers/counts), so memory is about X twice.

Usage:
  make_cellxgene.py --h5ad adata_clustered.h5ad --cells cells_annotated.csv.gz --out cellxgene.h5ad
                    [--drop_cols "Pool,Sequence"] [--title "..."]
"""
import argparse
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

p = argparse.ArgumentParser()
p.add_argument("--h5ad", required=True)
p.add_argument("--cells", required=True, help="cells_annotated.csv.gz from sc_annotate")
p.add_argument("--out", required=True)
p.add_argument("--drop_cols", default="", help="obs columns to leave out (comma-separated)")
p.add_argument("--title", default="")
args = p.parse_args()


def log(msg):
    print(f"[INFO] {msg}", flush=True)


with h5py.File(args.h5ad, "r") as f:
    obs = read_elem(f["obs"])
    var = read_elem(f["var"])
    umap = read_elem(f["obsm/X_umap"])
    log(f"reading X {f['X'].attrs.get('shape', '')} ...")
    X = read_elem(f["X"])
log(f"{X.shape[0]:,} cells x {X.shape[1]:,} genes, {X.nnz / 1e6:,.0f} M non-zero")

# ---- obs: add cell types, keep useful columns -------------------------------------------
cells = pd.read_csv(args.cells, index_col="cell", dtype={"cell": str, "sample": str})
missing = obs.index.difference(cells.index)
if len(missing):
    log(f"{len(missing):,} cells without annotation (labelled Unassigned)")
cells = cells.reindex(obs.index)
first = pd.DataFrame(index=obs.index)
first["cell_type"] = cells["cell_type"].fillna("Unassigned")
for c in cells.columns:                 # clusters at the chosen resolution (may not be in the h5ad yet)
    if c.startswith("leiden_"):
        obs[c] = cells[c].astype(str)
if "subcluster" in cells and cells["subcluster"].notna().any():
    first["subcluster"] = cells["subcluster"].fillna(first["cell_type"]).replace("", np.nan).fillna(first["cell_type"])

drop = {c.strip() for c in args.drop_cols.split(",") if c.strip()}
keep = []
for c in obs.columns:
    s = obs[c]
    if c in drop or s.isna().all():
        continue
    if not pd.api.types.is_numeric_dtype(s) and s.nunique(dropna=True) <= 1:
        continue                     # same value for every cell: nothing to colour by
    keep.append(c)
obs = pd.concat([first, obs[keep]], axis=1)
for c in obs.columns:                # strings -> categorical (what cellxgene groups by)
    if not pd.api.types.is_numeric_dtype(obs[c]):
        obs[c] = obs[c].astype(str).replace({"nan": "NA"}).astype("category")
obs.index = obs.index.astype(str)
log("obs columns: " + ", ".join(obs.columns))

# ---- var: unique gene symbols ---------------------------------------------------------
var = var[[c for c in ("gene_ids", "feature_types") if c in var.columns]].copy()
var.index = var.index.astype(str)
if not var.index.is_unique:
    var.index = pd.Index(ad.utils.make_index_unique(pd.Index(var.index)))
    log("made gene names unique")

# ---- write -----------------------------------------------------------------------------
if not sp.issparse(X):
    X = sp.csr_matrix(X)
log("converting X to CSC (fast gene look-up in cellxgene) ...")
X = sp.csc_matrix(X, dtype=np.float32)
umap = np.asarray(umap, dtype=np.float32)
if not np.isfinite(umap).all():
    sys.exit("X_umap has non-finite values")

adata = ad.AnnData(X=X, obs=obs, var=var, obsm={"X_umap": umap})
if args.title:
    adata.uns["title"] = args.title
out = Path(args.out)
out.parent.mkdir(parents=True, exist_ok=True)
adata.write_h5ad(out.with_suffix(".h5ad.part"))
out.with_suffix(".h5ad.part").rename(out)
log(f"wrote {out} ({out.stat().st_size / 1e9:.2f} GB)")
