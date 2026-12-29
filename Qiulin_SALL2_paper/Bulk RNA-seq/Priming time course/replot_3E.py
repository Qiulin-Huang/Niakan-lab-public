"""Draw the guided priming heatmaps, keeping gene labels attached to the data."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import zscore

BASE = Path(__file__).resolve().parent
MARKERS = {
    "Trophectoderm": "MUC15 ERVW-1 ERVV-1 HOPX ERVV-2 H19 HTRA4 ERVFRD-1 CDX2 PGF STS CEBPA LAMA1".split(),
    "Primitive endoderm": "DAB2 LIFR BMP6 GAB2 GATA4 GATA6 PDGFRA SOX17 FOXA2 APOA1 HNF4A".split(),
}
TIMES = ["naive", "day 5", "day 10", "p5"]
CLONES = [("B2", "B11", "F12"), ("B10", "E11", "C3")]


def plot(matrix, output):
    values = pd.read_csv(matrix, index_col=0)
    columns = [f"{clone} {t} (G)" for gt in CLONES for t in TIMES for clone in gt]
    if not values.index.is_unique or not values.columns.is_unique:
        raise ValueError("Use unique gene and library names.")
    output.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(9.1, 7.3))
    grid = fig.add_gridspec(
        2,
        2,
        width_ratios=[1, 0.018],
        height_ratios=[13, 11],
        left=0.174,
        right=0.923,
        top=0.84,
        bottom=0.086,
        hspace=0.20,
        wspace=0.045,
    )
    all_scores = []
    for i, (title, genes) in enumerate(MARKERS.items()):
        # Select by explicit row and column order. Get displayed labels from this same frame.
        sub = values.loc[genes, columns]
        data = pd.DataFrame(
            zscore(sub.to_numpy(), axis=1, ddof=0), index=sub.index, columns=sub.columns
        )
        if not np.isfinite(data.to_numpy()).all():
            raise ValueError("Check for missing values or genes without between-sample variation.")
        all_scores.append(data)
        ax = fig.add_subplot(grid[i, 0])
        image = ax.imshow(data, cmap="coolwarm", aspect="auto", interpolation="none")
        ax.set_yticks(np.arange(len(data)), data.index, fontstyle="italic", fontsize=9)
        ax.set_xticks(range(24), [k.split(" ", 1)[0] for k in data.columns], fontsize=8)
        ax.tick_params(length=0, pad=5, top=False, labeltop=(i == 0), labelbottom=(i == 1))
        for edge in np.arange(2.5, 23, 3):
            ax.axvline(edge, color="white", lw=2.1 if edge == 11.5 else 0.7)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.text(
            -0.012,
            1.035 if i else 1.115,
            title,
            transform=ax.transAxes,
            clip_on=False,
            fontweight="bold",
            color="#1b3347",
            ha="right",
            va="bottom",
            fontsize=8.5,
        )
        if i == 0:
            for j, label in enumerate(["Naïve", "Day 5", "Day 10", "P5"] * 2):
                ax.text(
                    (j + 0.5) / 8,
                    1.115,
                    label,
                    transform=ax.transAxes,
                    ha="center",
                    va="bottom",
                    color="#203344",
                    fontsize=9,
                )
            for j, label in enumerate(["SALL2+/+   ·   Control", "SALL2−/−   ·   Mutant"]):
                ax.text(
                    0.25 + j * 0.5,
                    1.225,
                    label,
                    transform=ax.transAxes,
                    ha="center",
                    va="bottom",
                    fontsize=11,
                    fontweight="bold",
                    color="#14364f",
                )
                ax.plot(
                    [0.006 + j * 0.5, 0.494 + j * 0.5],
                    [1.197] * 2,
                    color="#536e80",
                    lw=1,
                    transform=ax.transAxes,
                    clip_on=False,
                )
        cb = fig.colorbar(image, cax=fig.add_subplot(grid[i, 1]))
        cb.outline.set_visible(False)
        cb.ax.tick_params(length=0, pad=4, labelsize=8)
        cb.set_label("Z-score", labelpad=5)
    fig.savefig(output / "Figure_3E.pdf")
    fig.savefig(output / "Figure_3E.png", dpi=300)
    plt.close(fig)
    pd.concat(all_scores).to_csv(output / "Figure_3E_zscores.csv", index_label="symbol")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, default=BASE / "tables/integrated_vsd.csv")
    parser.add_argument("--output", type=Path, default=BASE / "figures")
    args = parser.parse_args()
    plot(args.matrix, args.output)
