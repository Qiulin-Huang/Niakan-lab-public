"""Figure S4A guided volcano plots and S4G day-10 Gene Ontology enrichment."""

import argparse
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import gseapy as gp
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SHARED = os.environ.get("SALL2_INPUT_ROOT")
INPUT = Path(SHARED) / "Priming time course" if SHARED else ROOT / "inputs"
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
TIMES = {"Naive": "Naïve", "Day5": "Day 5", "Day10": "Day 10", "P5": "P5"}
COLORS = ["#1f77b4", "#ff7f0e"]


def volcanoes():
    fig, axes = plt.subplots(1, 4, figsize=(12.6, 3.65), sharey=True)
    summaries = []
    for ax, (time, title) in zip(axes, TIMES.items()):
        table = pd.read_csv(TABLES / f"{time}_Guided_DEG.csv")
        x = table["log2FoldChange"]
        p = table["padj"]
        keep = np.isfinite(x) & (p > 0) & (p <= 1)
        if (p == 0).any():
            raise ValueError(f"Undefined display height for adjusted p = 0 at {time}")
        x, p = x[keep], p[keep]
        highlight = (p < 0.05) & (x.abs() >= 1)
        y = -np.log10(p)
        ax.scatter(x, y, c=np.where(highlight, COLORS[1], COLORS[0]), s=8,
                   linewidths=0, alpha=0.7, rasterized=True)
        ax.set(xlim=(-4, 4), ylim=(0, 10), title=title, xlabel="log2 fold change")
        ax.set_xticks([-4, -2, 0, 2, 4])
        summaries.append({
            "time": time, "finite_points": len(x), "highlighted": int(highlight.sum()),
            "outside_axes": int(((x.abs() > 4) | (y > 10)).sum()),
        })
    axes[0].set_ylabel(r"$-\log_{10}$(adjusted p)")
    handles = [Line2D([], [], linestyle="none", marker="o", color=c, markersize=6, alpha=0.7)
               for c in COLORS]
    fig.legend(handles, ["Other genes", "Adjusted p < 0.05 and |log2 fold change| ≥ 1"],
               ncol=2, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(FIGURES / "Figure_S4A.pdf", dpi=300)
    plt.close(fig)
    pd.DataFrame(summaries).to_csv(TABLES / "Figure_S4A_summary.csv", index=False)


def gene_ontology():
    table = pd.read_csv(TABLES / "Day10_Guided_DEG.csv")
    ordered = table.dropna(subset=["log2FoldChange"]).sort_values("log2FoldChange", ascending=False)
    ranks = ordered.set_index("GeneID").log2FoldChange
    if not ranks.index.is_unique or ranks.index.hasnans:
        raise ValueError("Expected one unique gene label per row")
    result = gp.prerank(
        rnk=ranks,
        gene_sets=str(INPUT / "c5.all.v2024.1.Hs.symbols.gmt"),
        seed=123,
        permutation_num=1000,
        min_size=15,
        max_size=500,
        weight=1.0,
        ascending=False,
        outdir=None,
    )
    report = result.res2d
    report.to_csv(TABLES / "Figure_S4G_all_C5.csv", index=False)
    # Filter and split the namespaces only after testing the full collection.
    positive = report.loc[(report["FDR q-val"] < 0.25) & (report["NES"] > 0)]
    for prefix in ("GOBP", "GOMF", "GOCC"):
        panel = positive[positive["Term"].str.startswith(prefix + "_")]
        top = panel.sort_values("NES", ascending=False).head(10)
        if top.empty:
            raise ValueError(f"No qualifying terms for {prefix}")
        top.to_csv(TABLES / f"Figure_S4G_{prefix}.csv", index=False)
        result.plot(terms=top["Term"].tolist(), ofname=str(FIGURES / f"Figure_S4G_{prefix}.pdf"))
        plt.close("all")
        print(prefix, len(top), "terms", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--volcanoes-only", action="store_true", help="Skip S4G and its C5 input")
    args = parser.parse_args()
    FIGURES.mkdir(exist_ok=True)
    volcanoes()
    if not args.volcanoes_only:
        gene_ontology()
