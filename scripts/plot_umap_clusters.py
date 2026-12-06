#!/usr/bin/env python3
"""umap_clusters.png: UMAP coloured by Leiden clusters at each resolution, with the resolution used for
cell-type annotation (--cluster_resolution) highlighted (frame + title).

Used by sc_cluster.py; can also be run on its own on a finished run (reads obs + X_umap from the h5ad):
  plot_umap_clusters.py --h5ad adata_clustered.h5ad --final 0.5 --out umap_clusters.png
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_cluster_metadata import default_palette

FINAL_COLOUR = "#c0392b"


def plot_umap_clusters(obs, umap, resolutions, final, outfile, palette=default_palette, seed=0):
    resolutions = sorted(set(resolutions) | {final})
    n = len(resolutions)
    ncol = min(3, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(6.5 * ncol, 6.0 * nrow + 0.6), squeeze=False)
    for ax in axes.flat[n:]:
        ax.axis("off")
    order = np.random.default_rng(seed).permutation(len(obs))
    point = max(0.2, min(4.0, 60000 / len(obs)))

    for ax, r in zip(axes.flat, resolutions):
        key = f"leiden_{r:g}"
        cats = obs[key].astype("category")
        levels = list(cats.cat.categories)
        colours = dict(zip(levels, palette(len(levels))))
        c = cats.map(colours).astype(object).to_numpy()
        ax.scatter(umap[order, 0], umap[order, 1], c=c[order], s=point, lw=0, rasterized=True)
        for lev in levels:
            xy = np.median(umap[(cats == lev).to_numpy()], axis=0)
            ax.text(xy[0], xy[1], lev, fontsize=8, weight="bold", ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.6))
        ax.set_xticks([]); ax.set_yticks([])
        is_final = abs(r - final) < 1e-9
        title = f"Leiden resolution {r:g} ({len(levels)} clusters)"
        if is_final:
            ax.set_title(title + "\nused for cell-type annotation", loc="left", fontsize=11,
                         color=FINAL_COLOUR, weight="bold")
            for side in ax.spines.values():
                side.set_visible(True); side.set_color(FINAL_COLOUR); side.set_linewidth(2.5)
        else:
            ax.set_title(title, loc="left", fontsize=11)
            for side in ax.spines.values():
                side.set_visible(False)
    n_final = obs[f"leiden_{final:g}"].nunique()
    fig.suptitle(f"Leiden clustering at {n} resolutions - cell types are assigned at resolution {final:g} "
                 f"({n_final} clusters, framed)", x=0.01, ha="left", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(outfile, dpi=150); plt.close(fig)


if __name__ == "__main__":
    import h5py
    from anndata.io import read_elem

    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--final", type=float, default=None,
                   help="resolution used for annotation (default: read from the h5ad)")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    with h5py.File(a.h5ad, "r") as f:
        obs = read_elem(f["obs"])
        umap = read_elem(f["obsm/X_umap"])
        key = read_elem(f["uns/sc_cluster/cluster_key"]) if "uns/sc_cluster/cluster_key" in f else "leiden_0.5"
    final = a.final if a.final is not None else float(str(key).replace("leiden_", ""))
    res = [float(c.replace("leiden_", "")) for c in obs.columns if c.startswith("leiden_")]
    plot_umap_clusters(obs, np.asarray(umap), res, final, a.out)
    print(f"[INFO] wrote {a.out} (final resolution {final:g})")
