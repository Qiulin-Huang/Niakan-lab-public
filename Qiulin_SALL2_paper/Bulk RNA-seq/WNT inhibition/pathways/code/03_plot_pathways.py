"""Plot the Hallmark WNT traces and the union of the top GO terms in the two contrasts."""

import json
import textwrap
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "tables"
FIG = ROOT / "figures"
CONTRASTS = ["WT_UT_vs_KO_UT", "KO_XAV_vs_KO_DMSO"]
LABELS = ["WT UT vs KO UT", "KO XAV vs KO DMSO"]
COLORS = ["#3977A8", "#178F87"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "axes.linewidth": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)
FIG.mkdir(exist_ok=True)
G = pd.read_csv(TAB / "gsea_Hallmark_both.csv")
assert len(G.groupby(["collection", "contrast"])) == 2
assert G.method.eq("multilevel").all()
O = pd.read_csv(TAB / "go_ora_all.csv")


def fmt(x):
    if not np.isfinite(x):
        return "NA"
    if x < 1e-3:
        return f"{x:.1e}"
    return f"{x:.3f}"


def name(term):
    return (
        term.replace("HALLMARK_", "")
        .replace("REACTOME_", "")
        .replace("GOBP_", "")
        .replace("_", " ")
        .lower()
    )


def save(fig, stem):
    fig.savefig(FIG / (stem + ".pdf"))
    fig.savefig(FIG / (stem + ".svg"))
    fig.savefig(FIG / (stem + ".png"), dpi=600)


FOCAL = [("Hallmark", "HALLMARK_WNT_BETA_CATENIN_SIGNALING", "Hallmark WNT / beta-catenin")]
focal_rows = []
fig = plt.figure(figsize=(7.2, 3.65))
outer = fig.add_gridspec(
    1, 2, left=0.09, right=0.95, top=0.78, bottom=0.17, hspace=0.72, wspace=0.32
)
for i, (collection, term, title) in enumerate(FOCAL):
    for j, contrast in enumerate(CONTRASTS):
        row = G[(G.collection == collection) & (G.term == term) & (G.contrast == contrast)].iloc[0]
        focal_rows.append(row.to_dict())
        traces = json.loads(
            (TAB / f"gsea_WNT_traces_multilevel_{collection}_{contrast}.json").read_text()
        )
        trace = traces[term]
        rank = pd.read_csv(
            TAB / f"gsea_effective_rank_multilevel_{collection}_{contrast}.rnk",
            sep="\t",
            names=["gene", "stat"],
        )
        res = np.asarray(trace["RES"])
        hits = np.asarray(trace["hits"], dtype=int)
        n = len(rank)
        assert len(res) == n and abs(res[-1]) < 1e-7
        sub = outer[i, j].subgridspec(3, 1, height_ratios=[2.4, 0.36, 0.7], hspace=0.04)
        ax = fig.add_subplot(sub[0])
        barcode = fig.add_subplot(sub[1], sharex=ax)
        metric = fig.add_subplot(sub[2], sharex=ax)
        ax.plot(np.arange(n), res, color=COLORS[j], lw=1.15)
        ax.axhline(0, color="#9AA4AD", ls="--", lw=0.65)
        ax.set_ylim(-0.8, 0.5)
        ax.set_xlim(0, n - 1)
        ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        ax.set_ylabel("Running ES" if j == 0 else "")
        ax.set_title(title, fontsize=8.2, fontweight="bold", pad=7)
        ax.text(
            0.98,
            0.96,
            f"NES = {row.nes:.2f}   q = {fmt(row.q_BH)}\n{int(row.set_size_ranked)} mapped genes",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=6.5,
        )
        barcode.vlines(hits, 0, 1, color=COLORS[j], lw=0.35)
        barcode.set_ylim(0, 1)
        barcode.axis("off")
        metric.fill_between(np.arange(n), rank.stat.to_numpy(), color="#ACB5BD", lw=0)
        metric.axhline(0, color="#65717D", lw=0.45)
        metric.set_yticks([])
        metric.set_xticks([0, (n - 1) / 2, n - 1])
        metric.set_xticklabels(["1", f"{n // 2:,}", f"{n:,}"])
        metric.get_xticklabels()[0].set_ha("left")
        metric.get_xticklabels()[-1].set_ha("right")
        metric.set_xlabel("Ranked genes (signed DESeq2 Wald statistic)", fontsize=6.5, labelpad=2)
        if i == 0:
            fig.text(
                0.285 if j == 0 else 0.765,
                0.915,
                LABELS[j],
                ha="center",
                fontsize=10,
                fontweight="bold",
                color=COLORS[j],
            )

save(fig, "Figure_4G_Hallmark_WNT")
plt.close(fig)
pd.DataFrame(focal_rows).to_csv(TAB / "gsea_focal_WNT_results.csv", index=False)

DOWN = O[(O.direction == "down") & (O.threshold == "primary")].copy()


def go_plot(terms, title, subtitle, show_q=True):
    data = DOWN.set_index(["pathway", "contrast"])
    labels = [textwrap.fill(name(t), 44) for t in terms]
    height = max(5.0, 2.0 + len(terms) * 0.33)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, height), sharey=True)
    max_fe = 1
    for j, (ax, c) in enumerate(zip(axes, CONTRASTS)):
        for i, t in enumerate(terms):
            if (t, c) not in data.index:
                continue
            row = data.loc[(t, c)]
            fe = float(row.fold_enrichment)
            hit = int(row.overlap_count)
            max_fe = max(max_fe, fe)
            color = COLORS[j] if row.fdr_bh < 0.05 else "#B7BEC5"
            ax.scatter(
                fe, i, s=18 + hit * 2, color=color, edgecolor="white", linewidth=0.6, zorder=3
            )
            if show_q:
                ax.text(
                    1.02,
                    i,
                    f"{hit}; q={fmt(row.fdr_bh)}",
                    transform=ax.get_yaxis_transform(),
                    va="center",
                    fontsize=6.1,
                    color="#385064" if row.fdr_bh < 0.05 else "#707A82",
                )
        ax.axvline(1, color="#AAB3BA", ls="--", lw=0.7)
        ax.set_yticks(range(len(terms)))
        ax.set_yticklabels(labels, fontsize=7)
        ax.set_title(LABELS[j], fontsize=8.4, fontweight="bold", color=COLORS[j], pad=10)
        ax.set_xlabel("Fold enrichment", fontsize=7.5)
        ax.set_ylim(len(terms) - 0.5, -0.5)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    for ax in axes:
        ax.set_xlim(0, max_fe * 1.17)
    fig.subplots_adjust(
        left=0.46, right=0.87, top=1 - 0.92 / height, bottom=0.88 / height, wspace=0.95
    )
    fig.text(0.04, 0.975, title, va="top", fontsize=11, fontweight="bold")
    fig.text(0.04, 0.975 - 0.30 / height, subtitle, va="top", fontsize=7)
    summary = pd.read_csv(TAB / "go_ora_analysis_summary.csv")
    d = summary[(summary.direction == "down") & (summary.threshold == "primary")].set_index(
        "contrast"
    )
    foot = "Downregulated genes include {} of {} annotated genes (WT/KO) and {} of {} (XAV/DMSO).\nArea scales with overlap. Color indicates BH q < 0.05. The dashed line marks no enrichment.".format(
        int(d.loc[CONTRASTS[0], "query_size"]),
        int(d.loc[CONTRASTS[0], "universe_size"]),
        int(d.loc[CONTRASTS[1], "query_size"]),
        int(d.loc[CONTRASTS[1], "universe_size"]),
    )
    fig.text(0.5, 0.025, foot, ha="center", fontsize=6.6, linespacing=1.5)
    return fig


chosen = set()
for c in CONTRASTS:
    chosen.update(
        DOWN[DOWN.contrast == c].sort_values(["fdr_bh", "pvalue", "pathway"]).head(10).pathway
    )
ordered = (
    DOWN[DOWN.pathway.isin(chosen)].groupby("pathway").fdr_bh.min().sort_values().index.tolist()
)

table = DOWN.loc[DOWN.pathway.isin(chosen)].copy()
table["display_order"] = table.pathway.map({name: i + 1 for i, name in enumerate(ordered)})
table.sort_values(["display_order", "contrast"]).to_csv(TAB / "Figure_S6F_terms.csv", index=False)
fig = go_plot(
    ordered,
    "Gene Ontology enrichment among downregulated genes",
    "The panel combines the ten lowest adjusted p values from each contrast.",
    False,
)
save(fig, "Figure_S6F_GO")
plt.close(fig)
