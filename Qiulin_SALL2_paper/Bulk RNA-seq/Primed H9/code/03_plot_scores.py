"""Figure S4F. Plot each clone and the within-group mean and sample SD."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "tables"
OUT = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)
WT = "#336C99"
KO = "#CE6947"
INK = "#233443"
GRAY = "#B8C1C8"
BLUE = "#315F9D"
RED = "#BD4B4B"
plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    }
)


def save(fig, name):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(
            OUT / f"{name}.{ext}",
            dpi=600 if ext == "png" else 150,
            bbox_inches="tight",
            pad_inches=0.12,
        )
    fig.savefig(ROOT / "qc" / f"{name}_preview.png", dpi=150, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def scoreplot(ax, panel_name):
    x = pd.read_csv(TAB / "marker_panel_sample_scores.csv")
    x = x[x.panel == panel_name]
    for j, study in enumerate(["primed", "day10"]):
        for k, (gen, color) in enumerate([("WT", WT), ("KO", KO)]):
            vals = x[(x.study == study) & (x.genotype == gen)].score.to_numpy()
            pos = j * 3 + k
            ax.scatter(
                pos + np.array([-0.12, 0, 0.12]),
                vals,
                s=15,
                color=color,
                zorder=4,
                edgecolors="white",
                linewidth=0.3,
            )
            ax.errorbar(
                pos,
                vals.mean(),
                yerr=vals.std(ddof=1),
                fmt="_",
                color=color,
                lw=0.8,
                capsize=2,
                markersize=12,
            )
    ax.axhline(0, color="#CCCCCC", lw=0.6, zorder=0)
    ax.set_xticks([0.5, 3.5], ["Primed H9", "Day 10"])
    ax.set_xlim(-0.6, 4.6)
    ax.set_title(panel_name, loc="left", fontsize=8, pad=5)
    ax.set_ylabel("WT-centered score", fontsize=7)


if __name__ == "__main__":
    panels = ["TE / STB", "Primitive endoderm", "Core pluripotency", "WNT response"]
    fig, axes = plt.subplots(1, 4, figsize=(8.5, 2.8))
    table = pd.read_csv(TAB / "marker_panel_sample_scores.csv")
    for ax, name in zip(axes, panels):
        scoreplot(ax, name)
        n = table.loc[table.panel == name, "n_genes"].unique()
        if len(n) != 1:
            raise ValueError("Expected the same markers in both experiments.")
        ax.set_title(f"{name} ({n[0]})", loc="left")
    fig.legend(
        handles=[
            Line2D([], [], color=c, marker="o", ls="none", label=label)
            for c, label in [(WT, "Control"), (KO, "SALL2-targeted")]
        ],
        ncol=2,
        loc="lower center",
        frameon=False,
        fontsize=8,
    )
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.27, top=0.88, wspace=0.6)
    save(fig, "Figure_S4F_marker_scores")
