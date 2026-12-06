#!/usr/bin/env python3
"""Choose the Leiden resolution for ROUGH cell typing: the lowest one that still finds every cell type.

A few resolutions are tried (default 0.1, 0.2, 0.3, 0.5, 1) on the same integrated neighbour graph as sc_cluster.
At each one the clusters are labelled with the marker panel exactly as sc_annotate does, and clusters with the
same label are merged. Chosen: the LOWEST resolution that
  - finds every cell type found at the finest resolution (types with >= max(30, 0.05%) cells there), and
  - gives the same label as the finest resolution to >= --min_agreement (98%) of the cells.
Lower resolutions merge different cell types; higher ones only cut the same types into more pieces.
Neighbourhood purity (mean share of a cell's nearest neighbours that are in its own cluster) is reported as
supporting evidence: it falls as the resolution rises, so the chosen clustering is also the purest usable one.

Outputs in --outdir:
  resolution_report.txt    the choice and the reason, in words (read this)
  purity_per_cluster.png   purity of every cluster at every resolution (the evidence)
  umap_clusters.png        UMAP at the first and last resolution and the chosen one (framed)
  barplot_cluster_samples.png, barplot_metadata.png   share of each sample / metadata group per final cluster
  dotplot_cluster_markers.png                         top 3 marker genes of each final cluster
  resolution_metrics.csv   per resolution: clusters, cell types, label agreement, lost types, purity, seconds
  cluster_purity.csv       purity of every cluster at every resolution
  chosen_clusters.csv.gz, chosen_resolution.txt, cluster_markers.csv   read by sc_annotate
  timing.csv               seconds per step
"""
import argparse
import os
import sys

_threads = next((sys.argv[i + 1] for i, a in enumerate(sys.argv[:-1]) if a == "--threads"), "8")
for _var in ("NUMBA_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = _threads

import time
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_cluster_metadata import plot_cluster_metadata
from plot_umap_clusters import plot_umap_clusters

warnings.filterwarnings("ignore", category=FutureWarning)


def plot_purity(cl, m, chosen, outfile, min_purity, min_cells, seed=0):
    """Purity of every cluster per resolution; clusters below the threshold are labelled with their number."""
    rng_p = np.random.default_rng(seed)
    res = sorted(cl["resolution"].unique())
    fig, ax = plt.subplots(figsize=(max(7, 1.3 * len(res) + 2), 5.2))
    y_lo = max(0.0, float(cl["purity"].min()) - 0.08)
    step = (1.02 - y_lo) * 0.035                        # vertical gap between stacked labels
    for k, r in enumerate(res):
        t = cl[cl["resolution"] == r]
        xs = np.full(len(t), k) + rng_p.uniform(-0.18, 0.18, len(t))
        colour = np.where(~t["assessed"], "#b0b7c0", np.where(t["passes"], "#3b78c2", "#c0392b"))
        ax.scatter(xs, t["purity"], s=np.clip(t["cells"] / cl["cells"].max() * 150, 8, 150), c=colour, alpha=0.75, lw=0)
        # failing clusters: labels stacked in a column right of the dots (no overlaps), thin line to each dot
        fail = (~t["passes"]).to_numpy()
        pts = sorted(zip(t["purity"][fail], xs[fail], t["cluster"][fail], t["cells"][fail]), reverse=True)
        y_prev = None
        for yv, x, c, n in pts:
            y_lab = yv if y_prev is None else min(yv, y_prev - step)
            y_prev = y_lab
            ax.plot([x, k + 0.27], [yv, y_lab], color="#c0392b", lw=0.4, alpha=0.6)
            ax.text(k + 0.29, y_lab, f"{c} ({n:,})", fontsize=6.5, color="#c0392b", va="center")
    ax.axhline(min_purity, color="#7f8c8d", ls=":", lw=1)
    ax.axvspan(res.index(chosen) - 0.4, res.index(chosen) + 0.4, color="#c0392b", alpha=0.08)
    ax.set_xticks(range(len(res))); ax.set_xlim(-0.5, len(res) - 0.1)
    ax.set_xticklabels([f"{r:g}\n({int(m.loc[r, 'clusters'])})" for r in res], fontsize=8)
    ax.set_xlabel("Leiden resolution (clusters)"); ax.set_ylabel("Neighbourhood purity"); ax.set_ylim(y_lo, 1.02)
    ax.set_title(f"Chosen {chosen:g}: lowest resolution that still finds every cell type (dotted line: purity {min_purity})\n"
                 f"(dot = cluster, size = cells; red = below, labelled 'cluster (cells)'; grey = under {min_cells} cells)",
                 loc="left", fontsize=10)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    fig.tight_layout(); fig.savefig(outfile, dpi=150); plt.close(fig)


if "--replot" in sys.argv:
    # redraw purity_per_cluster.png from the saved tables:  sc_resolution.py --replot <outdir>
    d = Path(sys.argv[sys.argv.index("--replot") + 1])
    cl_ = pd.read_csv(d / "cluster_purity.csv", dtype={"cluster": str})
    m_ = pd.read_csv(d / "resolution_metrics.csv", index_col="resolution")
    chosen_ = float(m_.index[m_["chosen"]][0])
    plot_purity(cl_, m_, chosen_, d / "purity_per_cluster.png", 0.75, 30)
    print(f"[INFO] redrew {d / 'purity_per_cluster.png'}")
    sys.exit(0)

p = argparse.ArgumentParser()
p.add_argument("--h5ad", required=True, help="adata_clustered.h5ad from sc_cluster")
p.add_argument("--outdir", required=True)
p.add_argument("--resolutions", default="0.1,0.2,0.3,0.5,1")
p.add_argument("--markers", required=True, help="marker panel used by sc_annotate (cell_type,genes)")
p.add_argument("--min_score", type=float, default=0.1, help="as sc_annotate: best score at or below this = Unassigned")
p.add_argument("--min_agreement", type=float, default=0.98, help="share of cells labelled as at the finest resolution")
p.add_argument("--min_purity", type=float, default=0.75, help="reference line in the plot and report only")
p.add_argument("--min_cells", type=int, default=30, help="smaller clusters are drawn in grey")
p.add_argument("--plot_cols", default="", help="metadata columns for barplot_metadata.png")
p.add_argument("--threads", type=int, default=8)
p.add_argument("--seed", type=int, default=0)
args = p.parse_args()

sc.settings.n_jobs = args.threads
sc.settings.verbosity = 0
out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(args.seed)
resolutions = sorted({float(r) for r in args.resolutions.split(",") if r.strip()})
timing = {}


def log(msg):
    print(f"[INFO] {msg}", flush=True)


def timed(name, t0):
    timing[name] = timing.get(name, 0) + time.perf_counter() - t0


t0 = time.perf_counter()
adata = sc.read_h5ad(args.h5ad)
timed("read data", t0)
info = adata.uns.get("sc_cluster", {})
rep = info.get("use_rep", "X_pca_harmony" if "X_pca_harmony" in adata.obsm else "X_pca")
n_pcs, n_neighbors = int(info.get("n_pcs", 30)), int(info.get("n_neighbors", 15))
log(f"{adata.n_obs:,} cells; resolutions {', '.join(f'{r:g}' for r in resolutions)}")

# ---- neighbour graph (same settings as sc_cluster) and clustering ----------------------------
t0 = time.perf_counter()
sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs, use_rep=rep, random_state=args.seed)
timed("neighbour graph", t0)
knn = adata.obsp["distances"].tocsr()                 # each row: the cell's nearest neighbours
rows_of = np.repeat(np.arange(adata.n_obs), np.diff(knn.indptr))
cols_of = knn.indices

clusters, per_res, rows = {}, {}, []
for r in resolutions:
    t0 = time.perf_counter()
    sc.tl.leiden(adata, resolution=r, key_added=f"leiden_{r:g}", flavor="igraph", n_iterations=2,
                 directed=False, random_state=args.seed)
    y = adata.obs[f"leiden_{r:g}"].astype(str).to_numpy()
    clusters[r] = y
    per_res[(r, "leiden_s")] = time.perf_counter() - t0
    timed("Leiden clustering", t0)

    t0 = time.perf_counter()
    codes, labels = pd.factorize(y)
    same = (codes[rows_of] == codes[cols_of]).astype(float)
    cell_purity = np.bincount(rows_of, weights=same, minlength=adata.n_obs) / np.maximum(np.diff(knn.indptr), 1)
    pur = pd.Series(cell_purity).groupby(codes).mean()
    size = pd.Series(codes).value_counts()
    for k, c in enumerate(labels):
        rows.append({"resolution": r, "cluster": c, "cells": int(size[k]), "purity": round(float(pur[k]), 3)})
    per_res[(r, "purity_s")] = time.perf_counter() - t0
    timed("neighbourhood purity", t0)
    log(f"resolution {r:g}: {len(labels)} clusters, lowest purity {pur.min():.2f}")

cl = pd.DataFrame(rows)
cl["assessed"] = cl["cells"] >= args.min_cells
cl["passes"] = (cl["purity"] >= args.min_purity) | ~cl["assessed"]
cl.to_csv(out / "cluster_purity.csv", index=False)
a = cl[cl["assessed"]]
m = a.groupby("resolution").agg(clusters_assessed=("cluster", "size"), lowest_purity=("purity", "min"),
                                median_purity=("purity", "median"),
                                failing_clusters=("passes", lambda s: int((~s).sum())))
m.insert(0, "clusters", cl.groupby("resolution").size())
m["too_small"] = cl[~cl["assessed"]].groupby("resolution").size().reindex(m.index).fillna(0).astype(int)
m["leiden_s"] = [round(per_res[(r, "leiden_s")], 1) for r in m.index]
m["purity_s"] = [round(per_res[(r, "purity_s")], 2) for r in m.index]

# ---- label the clusters at every resolution, as sc_annotate does -------------------------------
t0 = time.perf_counter()
types = []
for _, row in pd.read_csv(args.markers).iterrows():
    genes = [g.strip() for g in str(row["genes"]).split(";") if g.strip() in adata.var_names]
    if genes:
        sc.tl.score_genes(adata, genes, score_name=f"score_{row['cell_type']}", random_state=args.seed)
        types.append(row["cell_type"])
scores = adata.obs[[f"score_{t}" for t in types]].set_axis(types, axis=1)
cell_types = {}
for r in resolutions:
    means = scores.groupby(clusters[r]).mean()
    best = means.idxmax(axis=1).where(means.max(axis=1) > args.min_score, "Unassigned")
    cell_types[r] = best.reindex(clusters[r]).to_numpy()
timed("cell-type labels", t0)

# ---- the rule ----------------------------------------------------------------------------------
finest = resolutions[-1]
n_ref = pd.Series(cell_types[finest]).value_counts().drop("Unassigned", errors="ignore")
must_find = set(n_ref.index[n_ref >= max(30, 0.0005 * adata.n_obs)])
m["cell_types"] = [len(set(cell_types[r]) - {"Unassigned"}) for r in m.index]
m["unassigned_pct"] = [round(100 * float(np.mean(cell_types[r] == "Unassigned")), 2) for r in m.index]
m["agreement"] = [round(float(np.mean(cell_types[r] == cell_types[finest])), 4) for r in m.index]
m["lost_types"] = ["; ".join(sorted(must_find - set(cell_types[r]))) for r in m.index]
# the finest resolution always qualifies, so there is always a choice
chosen = float(m.index[(m["lost_types"] == "") & (m["agreement"] >= args.min_agreement)].min())
reason = (f"the lowest resolution that finds every cell type and labels >= {100 * args.min_agreement:g}% of cells "
          f"as resolution {finest:g} does")
m["chosen"] = m.index == chosen
m.to_csv(out / "resolution_metrics.csv")
key = f"leiden_{chosen:g}"

lines = [f"Chosen resolution: {chosen:g} ({int(m.loc[chosen, 'clusters'])} clusters, merged by label into "
         f"{int(m.loc[chosen, 'cell_types'])} cell types)",
         f"Why: {reason}.",
         "",
         "Lower resolutions merge different cell types; higher ones only cut the same types into more pieces.",
         f"Purity = share of a cell's {n_neighbors} nearest neighbours that are in its own cluster (supporting evidence).",
         "",
         f"{'resolution':>10}  {'clusters':>8}  {'cell types':>10}  {'same label':>10}  {'lowest purity':>13}  lost types"]
for r, row in m.iterrows():
    lines.append(f"{r:>10g}  {int(row['clusters']):>8}  {int(row['cell_types']):>10}  {100 * row['agreement']:>9.1f}%  "
                 f"{row['lowest_purity']:>13.2f}  {row['lost_types'] or '-'}" + ("   <- chosen" if r == chosen else ""))
fails = cl[~cl["passes"]]
if len(fails):
    lines += ["", f"Clusters with purity < {args.min_purity}:"]
    lines += [f"  resolution {r:g}: " + ", ".join(f"cluster {c} ({v:.2f}, {n:,} cells)"
                                                for c, v, n in zip(g["cluster"], g["purity"], g["cells"]))
              for r, g in fails.groupby("resolution")]
small = cl[(~cl["assessed"]) & (cl["resolution"] == chosen)]
if len(small):
    lines += ["", f"Very small clusters at {chosen:g}: " + ", ".join(f"cluster {c} ({n} cells)"
                                                              for c, n in zip(small["cluster"], small["cells"]))]
lines += ["", "Cell types: sc_annotate labels each cluster with the marker panel; clusters with the same label",
          "are merged into one cell type."]
(out / "resolution_report.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines), flush=True)

# ---- files for sc_annotate --------------------------------------------------------------------
pd.DataFrame({"cluster": clusters[chosen]}, index=pd.Index(adata.obs_names, name="cell")).to_csv(
    out / "chosen_clusters.csv.gz")
(out / "chosen_resolution.txt").write_text(f"{chosen:g}\n{reason}\n")
t0 = time.perf_counter()
idx = (adata.obs.groupby(key, observed=True, group_keys=False)
       .apply(lambda d: d.sample(min(len(d), 1000), random_state=args.seed)).index)
sub = adata[idx].copy()
sc.tl.rank_genes_groups(sub, groupby=key, method="wilcoxon", pts=True, use_raw=False)
mk = [sc.get.rank_genes_groups_df(sub, group=c).head(100).assign(cluster=c) for c in sub.obs[key].cat.categories]
pd.concat(mk).rename(columns={"names": "gene"}).to_csv(out / "cluster_markers.csv", index=False)
top3 = {str(d["cluster"].iloc[0]): d.loc[d["logfoldchanges"] > 0, "names"].head(3).tolist() for d in mk}
dp = sc.pl.dotplot(sub, {c: g for c, g in top3.items() if g}, groupby=key, standard_scale="var", show=False,
                   return_fig=True)
dp.savefig(out / "dotplot_cluster_markers.png", dpi=150, bbox_inches="tight"); plt.close("all")
del sub
timed("markers of chosen clusters", t0)

# ---- figures ------------------------------------------------------------------------------------
plot_purity(cl, m, chosen, out / "purity_per_cluster.png", args.min_purity, args.min_cells, args.seed)

plot_umap_clusters(adata.obs, np.asarray(adata.obsm["X_umap"]), [resolutions[0], resolutions[-1]], chosen,
                   out / "umap_clusters.png", seed=args.seed)
plot_cols = [c.strip() for c in args.plot_cols.split(",") if c.strip() in adata.obs.columns]
plot_cluster_metadata(adata.obs, key, plot_cols, out / "barplot_metadata.png")
plot_cluster_metadata(adata.obs, key, ["sample"], out / "barplot_cluster_samples.png")

tt = pd.Series(timing).round(1).rename("seconds"); tt.index.name = "step"
tt.to_csv(out / "timing.csv")
log("seconds per step:\n" + tt.to_string())
