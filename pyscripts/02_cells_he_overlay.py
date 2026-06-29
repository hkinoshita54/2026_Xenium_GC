#!/usr/bin/env python
"""
02_cells_he_overlay.py

Purpose:
    Load the cell-level Xenium data (696k segmented cells x 377-gene panel) into a
    sparse AnnData with cell centroids, map cells into the H&E image frame using the
    10x alignment affine, and render (a) feature/cluster overlays on H&E and
    (b) side-by-side H&E vs spatial feature plots. A zoom helper reads the full-res
    H&E for crops.

Inputs (LOCAL, non-synced — see config/data_paths.md):
    ~/xenium_data/BS06-9313-8_Tumor/
      cell_feature_matrix/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}
      cells.csv.gz                      cell centroids (microns) + areas/counts
      analysis/clustering/gene_expression_graphclust/clusters.csv
      alignment/matrix.csv              3x3 affine: H&E_px -> Xenium_px (0.2125 um/px)
      BS06-9313-8_Tumor__2.svs          H&E whole-slide (pyramidal Aperio SVS)
      experiment.xenium                 (pixel_size)

Outputs:
    data/processed/02_xenium_cells.h5ad
    results/figures/02_he_overlay_<gene>.png
    results/figures/02_sidebyside_<gene>.png
    results/figures/02_he_overlay_clusters.png

Key transform:
    he_px_fullres = inv(M) @ [x_um/0.2125, y_um/0.2125, 1]   (verified 100% in-bounds)

Conda environment: xenium
Example:
    conda run -n xenium python scripts/02_cells_he_overlay.py --gene EPCAM
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import tifffile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "BS06-9313-8_Tumor"
PROC = ROOT / "data" / "processed"
FIG = ROOT / "plot" / "02_cells_he_overlay"
for d in (PROC, FIG):
    d.mkdir(parents=True, exist_ok=True)

PIXEL_SIZE = 0.2125  # um/px (experiment.xenium)
SVS = DATA / "BS06-9313-8_Tumor__2.svs"


# ----------------------------------------------------------------------------
# Load cells -> AnnData (cached)
# ----------------------------------------------------------------------------
def load_cells(rebuild=False):
    h5 = PROC / "02_xenium_cells.h5ad"
    if h5.exists() and not rebuild:
        return sc.read_h5ad(h5)

    print("Loading cell_feature_matrix ...")
    adata = sc.read_10x_mtx(DATA / "cell_feature_matrix", gex_only=True)
    print(f"  {adata.n_obs:,} cells x {adata.n_vars} genes")

    cells = pd.read_csv(DATA / "cells.csv.gz").set_index("cell_id")
    cells = cells.loc[adata.obs_names]
    adata.obs["x_um"] = cells["x_centroid"].values
    adata.obs["y_um"] = cells["y_centroid"].values
    adata.obs["cell_area"] = cells["cell_area"].values
    adata.obs["nucleus_area"] = cells["nucleus_area"].values
    adata.obs["total_counts"] = cells["transcript_counts"].values
    adata.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].values  # microns

    # 10x graph-based clusters
    clu = pd.read_csv(DATA / "analysis/clustering/gene_expression_graphclust/clusters.csv"
                      ).set_index("Barcode")
    adata.obs["xenium_cluster"] = (
        clu.reindex(adata.obs_names)["Cluster"].astype("Int64").astype(str)
        .astype("category").values
    )

    # H&E pixel coordinates (full-res) via inverse alignment affine
    M = np.loadtxt(DATA / "alignment/matrix.csv", delimiter=",")
    Minv = np.linalg.inv(M)
    xpx = adata.obsm["spatial"] / PIXEL_SIZE
    P = np.hstack([xpx, np.ones((len(xpx), 1))])
    he = (Minv @ P.T).T[:, :2]
    adata.obsm["he_px"] = he  # full-res H&E pixels
    adata.uns["he_fullres_wh"] = [95616, 39086]

    adata.write(h5)
    print(f"  saved -> {h5}")
    return adata


def read_he_level(level):
    """Read an H&E pyramid level as an array; return (img, downsample_factor)."""
    with tifffile.TiffFile(SVS) as tf:
        lv = tf.series[0].levels
        img = lv[level].asarray()
    full_w = 95616
    factor = full_w / img.shape[1]
    return img, factor


# ----------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------
def overlay_on_he(adata, color, out, level=2, point_size=0.5, cmap="magma",
                  categorical=False, subsample=None, title=None):
    img, f = read_he_level(level)
    he = adata.obsm["he_px"] / f
    idx = np.arange(adata.n_obs)
    if subsample and adata.n_obs > subsample:
        idx = np.random.default_rng(0).choice(adata.n_obs, subsample, replace=False)

    fig, ax = plt.subplots(figsize=(16, 16 * img.shape[0] / img.shape[1]))
    ax.imshow(img)
    if categorical:
        cats = adata.obs[color].astype("category").cat.categories
        cm = plt.get_cmap("tab20")
        for i, c in enumerate(cats):
            m = (adata.obs[color].values[idx] == c)
            ax.scatter(he[idx][m, 0], he[idx][m, 1], s=point_size,
                       color=cm(i % 20), label=str(c), linewidths=0)
        ax.legend(markerscale=8, ncol=3, fontsize=7, loc="upper right", framealpha=0.9)
    else:
        vals = _feature_values(adata, color)[idx]
        sct = ax.scatter(he[idx][:, 0], he[idx][:, 1], c=vals, s=point_size,
                         cmap=cmap, linewidths=0, vmax=np.percentile(vals, 99))
        plt.colorbar(sct, ax=ax, fraction=0.025, pad=0.01, label=color)
    ax.set_xlim(0, img.shape[1]); ax.set_ylim(img.shape[0], 0)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title or f"{color} on H&E")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)
    print(f"  saved {out}")


def side_by_side(adata, gene, out, level=2, point_size=0.5, cmap="magma"):
    img, f = read_he_level(level)
    he = adata.obsm["he_px"] / f
    vals = _feature_values(adata, gene)

    fig, axes = plt.subplots(1, 2, figsize=(24, 12 * img.shape[0] / img.shape[1]))
    axes[0].imshow(img); axes[0].set_title("H&E")
    sct = axes[1].scatter(he[:, 0], he[:, 1], c=vals, s=point_size, cmap=cmap,
                          linewidths=0, vmax=np.percentile(vals, 99))
    axes[1].set_facecolor("black")
    axes[1].set_title(f"{gene} (log-norm)")
    plt.colorbar(sct, ax=axes[1], fraction=0.025, pad=0.01)
    for ax in axes:
        ax.set_xlim(0, img.shape[1]); ax.set_ylim(img.shape[0], 0)
        ax.set_aspect("equal"); ax.axis("off")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)
    print(f"  saved {out}")


def _feature_values(adata, gene):
    x = adata[:, gene].X
    return np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", default="EPCAM")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--level", type=int, default=2, help="H&E pyramid level (2=16x down)")
    args = ap.parse_args()

    adata = load_cells(rebuild=args.rebuild)

    # Normalize for expression plots (keep raw counts in layer)
    if "lognorm" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()

    g = args.gene
    if g not in adata.var_names:
        raise SystemExit(f"{g} not in panel. Example genes: {list(adata.var_names[:15])}")

    overlay_on_he(adata, g, FIG / f"02_he_overlay_{g}.png", level=args.level,
                  title=f"{g} expression on H&E (cell-level)")
    side_by_side(adata, g, FIG / f"02_sidebyside_{g}.png", level=args.level)
    overlay_on_he(adata, "xenium_cluster", FIG / "02_he_overlay_clusters.png",
                  level=args.level, categorical=True, point_size=0.4,
                  title="10x Xenium graph clusters on H&E")
    print("Done.")


if __name__ == "__main__":
    main()
