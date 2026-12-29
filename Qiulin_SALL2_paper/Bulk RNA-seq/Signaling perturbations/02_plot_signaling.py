"""Plot the ten DESeq2 contrasts and 36 day-10 marker profiles."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns
from statsmodels.nonparametric.smoothers_lowess import lowess

ROOT = Path(__file__).resolve().parent
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
GROUPS = ("Control", "Knockout")
CONDITIONS = ("E6", "E6+TGFb", "E6+FGF2", "E6+TGFb+FGF2", "E8")
GENES = {
    "Pluripotency": "POU5F1 NANOG SOX2 DPPA4 DNMT3A DNMT3B DNMT3L DPPA3 KLF17",
    "Trophectoderm": "CDX2 CGB1 GCM1 ERVV-1 ERVW-1 ERVV-2 ERVFRD-1 H19 HOPX",
    "Primitive endoderm": "GATA4 GATA6 SOX17 PDGFRA FOXA2 HNF1B HNF4A FN1 APOA1",
    "WNT targets": "AXIN2 LGR4 LGR5 LEF1 CCND1 TCF7 TCF7L1 TCF7L2 DKK1",
}
COLORS = ("#1f77b4", "#ff7f0e")
SEED = 614
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 9})


def pretty(label):
    return label.replace("TGFb", "TGFβ").replace("_knockout", " KO").replace("_control", " WT")


def volcanoes():
    comparisons = pd.read_csv(TABLES / "contrasts.csv")
    summaries = []
    for panels, rows, cols, filename in [
        (["6A", "6B"], 2, 2, "Figure_6AB"),
        (["S7A"], 1, 6, "Figure_S7A"),
    ]:
        subset = comparisons[comparisons.panel.isin(panels)]
        if len(subset) != rows * cols:
            raise ValueError("Missing or extra contrasts for " + filename)
        fig, axes = plt.subplots(
            rows,
            cols,
            figsize=(3.45 * cols, 3.35 * rows + 0.65),
            sharex=True,
            sharey=True,
            squeeze=False,
        )
        for ax, rec in zip(axes.flat, subset.itertuples()):
            df = pd.read_csv(TABLES / rec.file)
            ok = df.padj.notna() & df.log2FoldChange.notna()
            hit = (df.padj < 0.05) & (df.log2FoldChange.abs() >= 1)
            summaries.append(
                {
                    "panel": rec.panel,
                    "contrast": rec.file,
                    "finite_adjusted_p": int(ok.sum()),
                    "highlighted": int(hit.sum()),
                }
            )
            # Preserve row order for superimposed points. Values above the plotting limit are clipped.
            sns.scatterplot(
                data=df[ok],
                x="log2FoldChange",
                y=-np.log10(df.padj[ok].clip(lower=1e-300)),
                hue=hit[ok],
                hue_order=[False, True],
                palette=list(COLORS),
                edgecolor="none",
                alpha=0.7,
                legend=False,
                s=19,
                ax=ax,
            )
            ax.set(
                xlim=(-8, 8),
                ylim=(0, 25),
                xticks=[-8, -4, 0, 4, 8],
                xlabel="log₂ fold change",
                ylabel="−log₁₀ adjusted p",
            )
            ax.set_title(
                f"{rec.panel}   {pretty(rec.numerator)}\nvs {pretty(rec.denominator)}",
                fontsize=10,
                loc="left",
            )
        fig.legend(
            handles=[
                Line2D([], [], linestyle="", marker="o", color=color, label=label)
                for color, label in zip(
                    COLORS, ["Other genes", "Adjusted p < 0.05 and |log₂ fold change| ≥ 1"]
                )
            ],
            loc="lower center",
            ncol=2,
            frameon=False,
        )
        sns.despine(fig)
        fig.tight_layout(rect=(0, 0.43 / fig.get_figheight(), 1, 1), h_pad=1.5)
        fig.savefig(FIGURES / (filename + ".pdf"))
        plt.close(fig)
    pd.DataFrame(summaries).to_csv(TABLES / "volcano_summary.csv", index=False)


def marker_profiles():
    matrix = pd.read_csv(TABLES / "DESeq_vsd_basic_multimapping_counts.csv", index_col="symbol")
    order = [f"{group} {condition}" for condition in CONDITIONS for group in GROUPS]
    markers = [gene for panel in GENES.values() for gene in panel.split()]
    long = (
        matrix.loc[markers]
        .reset_index()
        .melt(id_vars="symbol", var_name="Sample", value_name="Expression")
    )
    long[["Clone", "Condition"]] = long.Sample.str.split("_", n=1, expand=True)
    long = long[long.Condition.isin(CONDITIONS)].copy()
    long["Group"] = np.where(long.Clone.isin(["F12", "B2", "B11"]), "Control", "Knockout")
    long["Category"] = long.Group + " " + long.Condition
    sizes = long.groupby(["symbol", "Category"]).size()
    if (
        len(sizes) != len(markers) * len(order)
        or not (sizes == 3).all()
        or long.Expression.isna().any()
    ):
        raise ValueError("Each gene requires three clones per group in each of the five media.")
    summary = long.groupby(["symbol", "Category"]).Expression.agg(["mean", "min", "median", "max"])
    summary.to_csv(TABLES / "Figure_6C_summary.csv")
    fig, axes = plt.subplots(9, 4, figsize=(15, 22), sharex=True)
    for col, (title, labels) in enumerate(GENES.items()):
        for row, gene in enumerate(labels.split()):
            ax = axes[row, col]
            values = long[long.symbol == gene]
            opts = dict(
                data=values,
                x="Category",
                y="Expression",
                hue="Group",
                order=order,
                hue_order=GROUPS,
                palette=list(COLORS),
                legend=False,
                dodge=False,
                ax=ax,
            )
            sns.boxplot(**opts, showcaps=False, linewidth=0.8)
            sns.swarmplot(**opts, size=2.5)
            for g, group in enumerate(GROUPS):
                # The two groups occupy alternating positions in the original plot.
                means = (
                    values.loc[values.Group == group]
                    .groupby("Category")
                    .Expression.mean()
                    .reindex(order)
                )
                smoothed = lowess(means.to_numpy(), np.arange(len(order)), frac=0.1, missing="drop")
                if smoothed.shape != (5, 2):
                    raise ValueError(f"Expected five means for {gene} in {group}")
                sns.regplot(
                    x=smoothed[:, 0],
                    y=smoothed[:, 1],
                    ax=ax,
                    color=["blue", "orange"][g],
                    ci=95,
                    n_boot=1000,
                    seed=SEED + 2 * (9 * col + row) + g,
                    scatter_kws={"s": 7},
                    line_kws={"lw": 1.1},
                )
            if row == 0:
                ax.set_title(title, fontsize=12, weight="bold")
            ax.set(xlabel="", ylabel=gene)
            ax.yaxis.label.set_fontstyle("italic")
            if row == 8:
                ax.set_xticks(
                    np.arange(0.5, 10, 2), [pretty(c) for c in CONDITIONS], rotation=40, ha="right"
                )
    handles = [
        Line2D([], [], marker="s", color=c, label=g, lw=0, markersize=9)
        for c, g in zip(COLORS, GROUPS)
    ]
    fig.legend(handles=handles, ncol=2, frameon=False, loc="upper center", fontsize=11)
    fig.supylabel("Variance-stabilized expression", x=0.004)
    sns.despine(fig)
    fig.tight_layout(rect=(0.013, 0, 1, 0.976), h_pad=1.0)
    fig.savefig(FIGURES / "Figure_6C.pdf")
    plt.close(fig)


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    volcanoes()
    marker_profiles()
