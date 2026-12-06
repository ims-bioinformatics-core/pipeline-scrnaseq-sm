#!/usr/bin/env python3
"""Cluster composition by metadata: barplot_metadata.png (same layout as barplot_cluster_samples.png).

Top panel: cluster sizes. Then one panel per metadata column: the share of each group in every
cluster, with an "All cells" bar on the left as the reference - a cluster whose colours differ
from "All cells" is enriched for that group.

Used by sc_cluster.py; can also be run on its own on a finished run (reads only obs from the h5ad):
  plot_cluster_metadata.py --h5ad adata_clustered.h5ad --cluster_key leiden_0.5 \
                           --cols "Condition 1,Sample sex,Batch" --out barplot_metadata.png
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

TAB20 = ["#1f77b4", "#ff7f0e", "#279e68", "#d62728", "#aa40fc", "#8c564b", "#e377c2", "#b5bd61", "#17becf",
         "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2", "#dbdb8d", "#9edae5",
         "#ad494a", "#8c6d31"]


def default_palette(n):
    if n <= len(TAB20):
        return TAB20[:n]
    cmap = plt.get_cmap("gist_ncar")
    return [matplotlib.colors.to_hex(cmap(i / n)) for i in range(n)]


def plot_cluster_metadata(obs, cluster_key, cols, outfile, palette=default_palette):
    cols = [c for c in cols if c in obs.columns and c != cluster_key]
    if not cols:
        cols = ["sample"]
    clusters = obs[cluster_key].astype("category")
    levels_c = list(clusters.cat.categories)
    sizes = clusters.value_counts().reindex(levels_c)
    labels = ["All cells"] + [str(c) for c in levels_c]
    x = np.r_[0, np.arange(len(levels_c)) + 1.6]          # gap after the "All cells" bar

    fig, axes = plt.subplots(len(cols) + 1, 1, figsize=(max(9, 0.35 * len(levels_c) + 5), 2.4 + 2.6 * len(cols)),
                             sharex=True, gridspec_kw={"height_ratios": [1] + [2] * len(cols)})
    a1 = axes[0]
    a1.bar(x[1:], sizes.to_numpy(), color="#3b78c2", width=0.85)
    a1.set_ylabel("Cells"); a1.set_yscale("log")
    a1.set_title(f"Clusters ({cluster_key}): size and share of each metadata group", loc="left")

    for ax, col in zip(axes[1:], cols):
        grp = obs[col].astype(str).replace({"nan": "NA"})
        tab = pd.crosstab(clusters, grp).reindex(levels_c)
        overall = tab.sum(axis=0)
        share = pd.concat([pd.DataFrame([overall], index=["All cells"]), tab])
        share = share.div(share.sum(axis=1), axis=0)
        bottom = np.zeros(len(share))
        for lev, colour in zip(share.columns, palette(len(share.columns))):
            ax.bar(x, share[lev].to_numpy(), bottom=bottom, color=colour, width=0.85, label=lev,
                   edgecolor=["#333333"] + ["none"] * len(levels_c), linewidth=0.8)
            bottom += share[lev].to_numpy()
        ax.set_ylabel(f"Share of cells\n{col}")
        ax.set_ylim(0, 1)
        ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0),
                  ncol=1 if len(share.columns) <= 12 else 2, title=col, title_fontsize=8)

    axes[-1].set_xticks(x); axes[-1].set_xticklabels(labels, rotation=0)
    axes[-1].get_xticklabels()[0].set_rotation(90)
    axes[-1].set_xlabel("Cluster")
    for ax in axes:
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
    fig.tight_layout(); fig.savefig(outfile, dpi=150); plt.close(fig)


if __name__ == "__main__":
    import h5py
    from anndata.io import read_elem

    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--cluster_key", default="leiden_0.5")
    p.add_argument("--cols", default="", help="metadata columns (comma-separated)")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    with h5py.File(a.h5ad, "r") as f:
        obs = read_elem(f["obs"])
    plot_cluster_metadata(obs, a.cluster_key, [c.strip() for c in a.cols.split(",") if c.strip()], a.out)
    print(f"[INFO] wrote {a.out}")
