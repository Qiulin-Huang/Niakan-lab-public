"""Figure 4J. Within-experiment median ratios and the genome-wide linear fit."""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy import stats

OUT_DIR = Path(__file__).resolve().parents[1]
FIG_DIR = OUT_DIR / "figures"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)
COUNT_PATH = OUT_DIR / "data/Exp_merged_filtered_symboled_stringent.csv"

# Symbol sets for highlighting genes in the scatter plot only.
# The three scores tested in Figure 4K have their own marker definitions.
GENE_SETS = {
    "TE-like": [
        "CDX2",
        "GATA2",
        "GATA3",
        "TFAP2C",
        "HAND1",
        "KRT7",
        "KRT8",
        "KRT18",
        "GCM1",
        "CGB1",
        "ERVW-1",
        "ERVV-2",
        "ERVFRD-1",
        "H19",
        "HOPX",
        "MUC15",
        "PGF",
        "HTRA4",
    ],
    "PrE-like": [
        "GATA4",
        "GATA6",
        "SOX17",
        "PDGFRA",
        "FOXA2",
        "HNF4A",
        "HNF1B",
        "APOA1",
        "DAB2",
        "LIFR",
        "GAB2",
        "BMP6",
        "FN1",
    ],
    "Pluripotency-associated": [
        "POU5F1",
        "NANOG",
        "SOX2",
        "DPPA4",
        "DNMT3A",
        "DNMT3B",
        "DNMT3L",
        "DPPA3",
        "KLF17",
    ],
}

REPRESENTATIVE_GENES = {
    "TE-like": ["CDX2", "GATA3", "HAND1"],
    "PrE-like": ["GATA4", "GATA6", "SOX17"],
    "Pluripotency-associated": ["POU5F1", "NANOG", "SOX2"],
}

MODULE_COLORS = {
    "TE-like": "#D55E00",
    "PrE-like": "#7A5195",
    "Pluripotency-associated": "#0072B2",
}


def median_ratio_size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2-style median-ratio size factors using all-positive genes."""
    array = counts.to_numpy(dtype=float)
    usable = np.all(array > 0, axis=1)
    if usable.sum() == 0:
        raise ValueError("No genes are positive in every sample; cannot estimate size factors")
    geometric_means = np.exp(np.log(array[usable]).mean(axis=1))
    ratios = array[usable] / geometric_means[:, None]
    return pd.Series(np.median(ratios, axis=0), index=counts.columns, name="size_factor")


def normalized_mean_lfc(
    counts: pd.DataFrame,
    denominator: list[str],
    numerator: list[str],
    pseudocount: float = 0.5,
) -> tuple[pd.Series, pd.Series, pd.DataFrame]:
    factors = median_ratio_size_factors(counts)
    normalized = counts.div(factors, axis=1)
    denominator_mean = normalized[denominator].mean(axis=1)
    numerator_mean = normalized[numerator].mean(axis=1)
    lfc = np.log2((numerator_mean + pseudocount) / (denominator_mean + pseudocount))
    return lfc, factors, normalized


def save_figure(fig: mpl.figure.Figure, stem: str, pdf: bool = True) -> None:
    if pdf:
        fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.png", bbox_inches="tight", facecolor="white", dpi=600)


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.labelsize": 7.5,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": 150,
        "savefig.dpi": 600,
    }
)


raw_counts = pd.read_csv(COUNT_PATH, index_col=0).round(0).astype(int)
# C. Genome-wide rescue effects. Each fold-change is estimated within its own
# sequencing batch using DESeq2-style size-factor normalized raw counts.
exp2_samples = ["F12", "B2", "B11", "B10", "C3", "E11"]
exp3_samples = ["B10_DMSO", "C3_DMSO", "E11_DMSO", "B10_XAV", "C3_XAV", "E11_XAV"]

genotype_lfc, exp2_factors, exp2_norm = normalized_mean_lfc(
    raw_counts[exp2_samples],
    denominator=["F12", "B2", "B11"],
    numerator=["B10", "C3", "E11"],
)
treatment_lfc, exp3_factors, exp3_norm = normalized_mean_lfc(
    raw_counts[exp3_samples],
    denominator=["B10_DMSO", "C3_DMSO", "E11_DMSO"],
    numerator=["B10_XAV", "C3_XAV", "E11_XAV"],
)

pd.concat(
    [
        exp2_factors.rename("size_factor").to_frame().assign(experiment="Exp2 genotype contrast"),
        exp3_factors.rename("size_factor").to_frame().assign(experiment="Exp3 treatment contrast"),
    ]
).rename_axis("sample").to_csv(TAB_DIR / "median_ratio_size_factors.csv")

rescue = pd.concat(
    [
        genotype_lfc.rename("log2FC_KO_vs_WT"),
        treatment_lfc.rename("log2FC_XAV_vs_DMSO_in_KO"),
    ],
    axis=1,
).dropna()
rescue.index.name = "gene"
rescue["abs_KO_log2FC_ge_1"] = rescue["log2FC_KO_vs_WT"].abs() >= 1
rescue["opposite_direction"] = rescue["log2FC_KO_vs_WT"] * rescue["log2FC_XAV_vs_DMSO_in_KO"] < 0
rescue["status"] = "KO shift < 2-fold"
rescue.loc[rescue["abs_KO_log2FC_ge_1"] & rescue["opposite_direction"], "status"] = (
    "counteracted by XAV"
)
rescue.loc[rescue["abs_KO_log2FC_ge_1"] & ~rescue["opposite_direction"], "status"] = (
    "same direction after XAV"
)
rescue["fractional_reversal"] = np.where(
    rescue["log2FC_KO_vs_WT"].abs() > 1e-12,
    -rescue["log2FC_XAV_vs_DMSO_in_KO"] / rescue["log2FC_KO_vs_WT"],
    np.nan,
)

gene_to_module = {}
for module, genes in GENE_SETS.items():
    for gene in genes:
        gene_to_module.setdefault(gene, module)
rescue["signature"] = [gene_to_module.get(gene, "not in fixed signatures") for gene in rescue.index]
representative_flat = {gene for genes in REPRESENTATIVE_GENES.values() for gene in genes}
rescue["representative_gene"] = rescue.index.isin(representative_flat)

rescue.reset_index().to_csv(TAB_DIR / "genome_wide_rescue_data.csv", index=False)

summary_rows: list[dict] = []
for threshold in (0.0, 0.5, 1.0, 1.5, 2.0):
    subset = rescue.loc[rescue["log2FC_KO_vs_WT"].abs() >= threshold]
    x = subset["log2FC_KO_vs_WT"].to_numpy()
    y = subset["log2FC_XAV_vs_DMSO_in_KO"].to_numpy()
    linear = stats.linregress(x, y)
    summary_rows.append(
        {
            "minimum_abs_KO_log2FC": threshold,
            "n_genes": len(subset),
            "pearson_r": stats.pearsonr(x, y)[0],
            "spearman_rho": stats.spearmanr(x, y)[0],
            "ordinary_regression_slope": linear.slope,
            "ordinary_regression_intercept": linear.intercept,
            "slope_through_origin": np.sum(x * y) / np.sum(x * x),
            "percent_opposite_direction": 100 * np.mean(x * y < 0),
        }
    )

rescue_summary = pd.DataFrame(summary_rows)
rescue_summary.to_csv(TAB_DIR / "genome_wide_rescue_summary.csv", index=False)


def draw_rescue_panel(container, ax, panel_label: str | None = None) -> None:
    x_col = "log2FC_KO_vs_WT"
    y_col = "log2FC_XAV_vs_DMSO_in_KO"
    lim = 4.5
    ax.add_patch(
        Rectangle((0, -lim), lim, lim, facecolor="#DDF1E8", edgecolor="none", alpha=0.55, zorder=-5)
    )
    ax.add_patch(
        Rectangle((-lim, 0), lim, lim, facecolor="#DDF1E8", edgecolor="none", alpha=0.55, zorder=-5)
    )

    small = rescue[~rescue["abs_KO_log2FC_ge_1"]]
    opposed = rescue[rescue["abs_KO_log2FC_ge_1"] & rescue["opposite_direction"]]
    same = rescue[rescue["abs_KO_log2FC_ge_1"] & ~rescue["opposite_direction"]]
    ax.scatter(
        small[x_col],
        small[y_col],
        s=3.5,
        color="#A9A9A9",
        alpha=0.24,
        linewidth=0,
        rasterized=True,
        zorder=1,
    )
    ax.scatter(
        opposed[x_col],
        opposed[y_col],
        s=7,
        color="#55A58C",
        alpha=0.52,
        linewidth=0,
        rasterized=True,
        zorder=2,
    )
    ax.scatter(
        same[x_col],
        same[y_col],
        s=7,
        color="#E69F00",
        alpha=0.45,
        linewidth=0,
        rasterized=True,
        zorder=2,
    )

    for module, marker in zip(GENE_SETS, ("o", "s", "D")):
        genes = [gene for gene in GENE_SETS[module] if gene in rescue.index]
        ax.scatter(
            rescue.loc[genes, x_col],
            rescue.loc[genes, y_col],
            s=22,
            marker=marker,
            color=MODULE_COLORS[module],
            edgecolor="white",
            linewidth=0.45,
            alpha=0.95,
            zorder=5,
        )

    line_x = np.array([-lim, lim])
    all_fit = stats.linregress(rescue[x_col], rescue[y_col])
    ax.plot(
        line_x,
        -line_x,
        color="#333333",
        lw=0.8,
        ls=(0, (4, 3)),
        label="Complete reversal (y=-x)",
        zorder=0,
    )
    ax.plot(
        line_x,
        all_fit.intercept + all_fit.slope * line_x,
        color="#111111",
        lw=1.0,
        label="Genome-wide fit",
        zorder=3,
    )
    ax.axhline(0, color="#777777", lw=0.65, zorder=0)
    ax.axvline(0, color="#777777", lw=0.65, zorder=0)

    label_offsets = {
        "CDX2": (7, -11),
        "GATA3": (7, -8),
        "HAND1": (7, 4),
        "GATA4": (-35, 8),
        "GATA6": (7, 8),
        "SOX17": (-33, -11),
        "POU5F1": (-45, 10),
        "NANOG": (7, 11),
        "SOX2": (7, 10),
    }
    for gene, offset in label_offsets.items():
        if gene not in rescue.index:
            continue
        module = next(key for key, genes in REPRESENTATIVE_GENES.items() if gene in genes)
        ax.annotate(
            gene,
            xy=(rescue.at[gene, x_col], rescue.at[gene, y_col]),
            xytext=offset,
            textcoords="offset points",
            fontsize=6.2,
            fontstyle="italic",
            color=MODULE_COLORS[module],
            arrowprops={"arrowstyle": "-", "color": MODULE_COLORS[module], "lw": 0.45},
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.66, "pad": 0.15},
            zorder=6,
        )

    row_all = rescue_summary.set_index("minimum_abs_KO_log2FC").loc[0.0]
    row_1 = rescue_summary.set_index("minimum_abs_KO_log2FC").loc[1.0]
    stats_text = (
        f"All genes: r={row_all['pearson_r']:.3f}, slope={row_all['ordinary_regression_slope']:.3f}\n"
        f"KO-shifted genes (|x|>=1): n={int(row_1['n_genes'])}\n"
        f"{row_1['percent_opposite_direction']:.1f}% counteracted by XAV"
    )
    ax.text(
        0.035,
        0.965,
        stats_text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.7,
        linespacing=1.35,
        bbox={
            "boxstyle": "round,pad=0.35",
            "facecolor": "white",
            "edgecolor": "#AAAAAA",
            "lw": 0.6,
            "alpha": 0.92,
        },
        zorder=8,
    )

    handles = [
        Line2D(
            [],
            [],
            marker="o",
            color="none",
            markerfacecolor="#55A58C",
            markeredgecolor="none",
            markersize=4.2,
            label="Counteracted by XAV (|x|>=1)",
        ),
        Line2D(
            [],
            [],
            marker="o",
            color="none",
            markerfacecolor="#E69F00",
            markeredgecolor="none",
            markersize=4.2,
            label="Same direction (|x|>=1)",
        ),
        Line2D(
            [],
            [],
            marker="o",
            color="none",
            markerfacecolor=MODULE_COLORS["TE-like"],
            markeredgecolor="white",
            markersize=4.8,
            label="TE-like signature",
        ),
        Line2D(
            [],
            [],
            marker="s",
            color="none",
            markerfacecolor=MODULE_COLORS["PrE-like"],
            markeredgecolor="white",
            markersize=4.8,
            label="PrE-like signature",
        ),
        Line2D(
            [],
            [],
            marker="D",
            color="none",
            markerfacecolor=MODULE_COLORS["Pluripotency-associated"],
            markeredgecolor="white",
            markersize=4.5,
            label="Pluripotency signature",
        ),
        Line2D([], [], color="#333333", lw=0.8, ls=(0, (4, 3)), label="Complete reversal (y=-x)"),
        Line2D([], [], color="#111111", lw=1.0, label="Genome-wide fit"),
    ]
    ax.legend(handles=handles, loc="lower left", frameon=False, handlelength=1.7, borderaxespad=0.4)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("log2FC (SALL2-/- vs SALL2+/+)\nuntreated, within Exp2")
    ax.set_ylabel("log2FC (SALL2-/- + XAV vs SALL2-/- + DMSO)\nwithin Exp3")
    ax.set_title(
        "Genome-wide reversal of the SALL2-null expression signature", fontweight="bold", pad=6
    )
    ax.text(
        3.9,
        -4.12,
        "KO-induced genes\nreduced by XAV",
        ha="right",
        va="bottom",
        fontsize=6.2,
        color="#397A67",
    )
    ax.text(
        -3.9,
        4.12,
        "KO-reduced genes\nincreased by XAV",
        ha="left",
        va="top",
        fontsize=6.2,
        color="#397A67",
    )
    ax.spines[["top", "right"]].set_visible(False)
    if panel_label:
        container.text(
            0.002, 0.995, panel_label, fontsize=12, fontweight="bold", va="top", ha="left"
        )


fig_c, ax_c = plt.subplots(figsize=(6.2, 5.9), constrained_layout=True)
draw_rescue_panel(fig_c, ax_c, panel_label="J")
save_figure(fig_c, "Figure_4J_genome_wide_rescue")
plt.close(fig_c)
