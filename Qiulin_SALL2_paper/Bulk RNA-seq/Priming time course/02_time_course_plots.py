"""Guided PCA and gene counts, day-10 volcano plots, and WNT receptor profiles."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA

BASE = Path(__file__).resolve().parent
TABLES = BASE / "tables"
FIGURES = BASE / "figures"
TIMES = ["naive", "day 5", "day 10", "p5"]
LABELS = ["Naïve", "Day 5", "Day 10", "P5"]
IDS = ["Naive", "Day5", "Day10", "P5"]
ARMS = {"G": "Guided", "S": "Spontaneous"}
COLORS = ["#1f77b4", "#ff7f0e"]
RECEPTORS = ["LGR4", "FZD4", "FZD5", "FZD7"]
TE = "MUC15 ERVW-1 ERVV-1 HOPX ERVV-2 H19 HTRA4 ERVFRD-1 CDX2 PGF STS CEBPA LAMA1".split()
PRE = "DAB2 LIFR BMP6 GAB2 GATA4 GATA6 PDGFRA SOX17 FOXA2 APOA1 HNF4A".split()
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 9})


def save(fig, name):
    fig.savefig(FIGURES / (name + ".pdf"), bbox_inches="tight", pad_inches=0.13)
    plt.close(fig)


def pca_panel(values, samples):
    # Fit on both arms, then display the guided libraries with their joint coordinates.
    model = PCA(n_components=3, svd_solver="full")
    scores = model.fit_transform(values.T)
    points = samples.copy()
    points[["PC1", "PC2", "PC3"]] = scores
    points.to_csv(TABLES / "pca_coordinates.csv")
    explained = model.explained_variance_ratio_
    pd.Series(explained, index=["PC1", "PC2", "PC3"], name="variance_ratio").to_csv(
        TABLES / "pca_variance.csv"
    )
    fig, ax = plt.subplots(figsize=(5.7, 4.35))
    sns.scatterplot(
        data=points.loc[points.arm == "G"],
        x="PC1",
        y="PC2",
        hue="time",
        hue_order=TIMES,
        style="genotype",
        style_order=["control", "knockout"],
        s=82,
        ax=ax,
    )
    ax.set(xlabel=f"PC1 ({explained[0]:.1%})", ylabel=f"PC2 ({explained[1]:.1%})")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    sns.despine(fig)
    save(fig, "Figure_3A")


def count_panel(de):
    summary = []
    for time in IDS:
        d = de[time, "G"]
        x = d.log2FoldChange
        hit = (d.padj < 0.05) & (x.abs() >= 1)
        summary.append(
            [time, (x > 0).sum(), (x < 0).sum(), ((x > 0) & hit).sum(), ((x < 0) & hit).sum()]
        )
    counts = pd.DataFrame(summary, columns=["time", "up", "down", "up_hit", "down_hit"])
    counts.to_csv(TABLES / "Figure_3B_counts.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(8.7, 3.6), layout="constrained")
    for ax, suffix, title in zip(
        axes, ["", "_hit"], ["All signed changes", "Twofold and adjusted p < 0.05"]
    ):
        for j, direction in enumerate(["down", "up"]):
            ax.bar(
                np.arange(4) + (j - 0.5) * 0.39,
                counts[direction + suffix],
                0.39,
                color=COLORS[j],
                label=direction.capitalize(),
            )
        ax.set_title(title, loc="left", weight="bold")
        ax.set_xticks(range(4), LABELS)
        ax.set_ylabel("Number of genes")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    axes[0].legend(frameon=False, ncol=2, loc="upper left")
    sns.despine(fig)
    save(fig, "Figure_3B")


def volcanoes(day10):
    ok = day10.padj.notna() & day10.log2FoldChange.notna()
    df = day10.loc[ok].copy()
    df["height"] = -np.log10(df.padj.clip(lower=1.0e-300))
    df["hit"] = (df.padj < 0.05) & (df.log2FoldChange.abs() >= 1)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.5), sharey=True)
    for ax, genes, title in zip(axes, [TE, PRE], ["Trophectoderm", "Primitive endoderm"]):
        sns.scatterplot(
            data=df,
            x="log2FoldChange",
            y="height",
            hue="hit",
            hue_order=[False, True],
            legend=False,
            palette=COLORS,
            alpha=0.7,
            s=18,
            edgecolor="none",
            ax=ax,
        )
        selected = df.loc[df.index.isin(genes)]
        if genes == TE:
            selected = selected[selected.hit & (selected.log2FoldChange > 0)]
        selected = selected.sort_values("height")
        selected.to_csv(
            TABLES / ("Figure_3C_labels.csv" if genes == TE else "Figure_3D_labels.csv")
        )
        # Stack labels outside the cloud. Place leaders in increasing order of height.
        for (name, row), pos in zip(selected.iterrows(), np.linspace(0.14, 0.97, len(selected))):
            ax.annotate(
                name,
                xy=(row.log2FoldChange, row.height),
                xycoords="data",
                xytext=(1.04, pos),
                textcoords="axes fraction",
                arrowprops=dict(arrowstyle="-", lw=0.53, color="#506276"),
                ha="left",
                va="center",
                fontstyle="italic",
                fontsize=8.5,
            )
        ax.set(
            xlim=(-3, 4),
            ylim=(0, max(8, df.height.max() * 1.04)),
            xlabel="log₂ fold change, mutant vs control",
            ylabel="−log₁₀ adjusted p",
        )
        ax.set_title(title, loc="left", weight="bold")
    fig.legend(
        handles=[
            Line2D([], [], marker="o", ls="", color=c, label=label)
            for c, label in zip(
                COLORS, ["Other genes", "Adjusted p < 0.05 and |log₂ fold change| ≥ 1"]
            )
        ],
        loc="lower center",
        frameon=False,
        ncol=2,
    )
    fig.subplots_adjust(wspace=0.40, bottom=0.18, right=0.87)
    sns.despine(fig)
    save(fig, "Figure_3CD")


def receptors(values, samples, de):
    scores = values.loc[RECEPTORS].T.join(samples)
    scores.to_csv(TABLES / "Figure_4F_expression.csv")
    tests = []
    fig, axes = plt.subplots(2, 4, figsize=(13.7, 6.6))
    for row, (arm, label) in enumerate(ARMS.items()):
        sub = scores.loc[scores.arm == arm]
        for j, gene in enumerate(RECEPTORS):
            ax = axes[row, j]
            opts = dict(
                data=sub,
                x="time",
                order=TIMES,
                y=gene,
                hue="genotype",
                hue_order=["control", "knockout"],
                dodge=True,
                palette=COLORS,
                legend=False,
                ax=ax,
            )
            sns.boxplot(**opts, showcaps=False, linewidth=0.8)
            sns.swarmplot(**opts, size=3.5)
            ax.set_xticks(range(4), LABELS)
            ax.set(xlabel="", ylabel="VST expression" if j == 0 else "")
            ax.set_title(gene + "   ·   " + label, loc="left", fontsize=10)
            for time in IDS:
                stats = de[time, arm].loc[gene]
                tests.append([gene, label, time, stats.log2FoldChange, stats.pvalue, stats.padj])
    pd.DataFrame(tests, columns=["gene", "arm", "time", "log2FoldChange", "pvalue", "padj"]).to_csv(
        TABLES / "Figure_4F_tests.csv", index=False
    )
    # The source notebook drew boxes and individual points. Report test values in the table.
    fig.legend(
        handles=[
            Line2D([], [], marker="s", ls="", color=c, label=label)
            for c, label in zip(COLORS, ["Control", "Knockout"])
        ],
        ncol=2,
        frameon=False,
        loc="lower center",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1), h_pad=2)
    sns.despine(fig)
    save(fig, "Figure_4F")


def main():
    FIGURES.mkdir(exist_ok=True)
    values = pd.read_csv(TABLES / "integrated_vsd.csv", index_col="symbol")
    samples = pd.read_csv(TABLES / "samples.csv", index_col="sample")
    if list(values.columns) != list(samples.index) or values.shape[1] != 48:
        raise ValueError("The sample table must match the 48 expression columns in order.")
    de = {
        (time, arm): pd.read_csv(TABLES / f"{time}_{label}_DEG.csv", index_col="GeneID")
        for arm, label in ARMS.items()
        for time in IDS
    }
    pca_panel(values, samples)
    count_panel(de)
    volcanoes(de["Day10", "G"])
    receptors(values, samples, de)


if __name__ == "__main__":
    main()
