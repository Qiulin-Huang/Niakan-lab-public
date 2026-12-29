"""Supplementary PCA, Leiden resolution diagnostics and Frizzled UMAPs."""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn import config_context
from sklearn.metrics import adjusted_rand_score, silhouette_score

from primed_wilcoxon import OUTPUT, load_cells
from plot_cells import DEST, finish


RESOLUTIONS = [0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4]
SAMPLES = {"WT": "#fcba03", "SALL2KO": "#ff006a"}
LIMITS = {"FZD4": (0.6, 1.5), "FZD5": (0.8, 2.0), "FZD7": (0.7, 1.6)}


def diagnostics(cells):
    """Recompute the Leiden sweep on the saved graph and all saved PCs."""
    key = "supplement_partition"
    records = []
    for resolution in RESOLUTIONS:
        sc.tl.leiden(cells, resolution=resolution, random_state=0, key_added=key)
        labels = cells.obs[key].to_numpy()
        count = len(np.unique(labels))
        if resolution == 0.1 and adjusted_rand_score(cells.obs["leiden_0.1"], labels) != 1:
            raise ValueError("Resolution 0.1 does not reproduce the saved partition.")
        score = np.nan
        if count > 1:
            with config_context(working_memory=256):
                score = silhouette_score(cells.obsm["X_pca"], labels, metric="euclidean")
        records.append((resolution, count, score))
        print(resolution, count, score, flush=True)
    df = pd.DataFrame(records, columns=["resolution", "clusters", "silhouette"])
    df.to_csv(OUTPUT / "Figure_S5B_resolution.csv", index=False)
    # The one-cluster partition has no silhouette score and is left off both plots.
    df = df.dropna(subset=["silhouette"])
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(4.6, 3.65), constrained_layout=True)
    for ax, column, label in zip(axes, ("silhouette", "clusters"), ("Silhouette score", "Clusters")):
        ax.plot(df["resolution"], df[column], marker="o", markersize=4)
        ax.set_ylabel(label)
    axes[1].set_xlabel("Leiden resolution")
    axes[1].set_yticks(sorted(df["clusters"].unique()))
    finish("Figure_S5B_resolution")


def projections(cells):
    cells.obs["leiden_0.1"] = pd.Categorical(
        cells.obs["leiden_0.1"].astype(str), categories=["1", "2", "3"]
    )
    if cells.obs["leiden_0.1"].isna().any() or set(cells.obs["Sample"]) != set(SAMPLES):
        raise ValueError("The saved sample and cluster labels are required.")
    sc.pl.pca(cells, color="Sample", dimensions=[(0, 1)], size=2, palette=SAMPLES, show=False)
    finish("Figure_S5A_samples")
    sc.pl.pca(cells, color="Sample", dimensions=[(0, 1)], size=10,
              palette={"WT": SAMPLES["WT"], "SALL2KO": "#e6e6e6"}, show=False)
    finish("Figure_S5A_WT")
    # Preserve the original draw order for the mutant inset.
    ax = sc.pl.pca(cells[cells.obs["Sample"] == "WT"], color="Sample",
                   size=10, palette={"WT": "#e6e6e6"}, show=False)
    sc.pl.pca(cells[cells.obs["Sample"] == "SALL2KO"], color="Sample",
              size=10, palette={"SALL2KO": SAMPLES["SALL2KO"]}, ax=ax, show=False)
    finish("Figure_S5A_SALL2KO")
    sc.pl.pca(cells, color="leiden_0.1", dimensions=[(0, 1)], size=2, show=False)
    finish("Figure_S5C_clusters")
    for gene, (low, high) in LIMITS.items():
        sc.pl.umap(cells, color=gene, use_raw=False, size=20, cmap="inferno",
                   vmin=low, vmax=high, show=False)
        finish(f"Figure_S6E_{gene}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plots-only", action="store_true", help="Skip the resolution sweep for S5B")
    args = parser.parse_args()
    DEST.mkdir(exist_ok=True, parents=True)
    sc.set_figure_params(dpi=100, dpi_save=300, facecolor="white", vector_friendly=True)
    cells = load_cells()
    projections(cells)
    if not args.plots_only:
        diagnostics(cells)
