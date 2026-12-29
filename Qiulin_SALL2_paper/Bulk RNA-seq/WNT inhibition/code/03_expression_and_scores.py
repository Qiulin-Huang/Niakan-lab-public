"""Reproducible manuscript rescue analysis. Run after 02_count_models.R.

Integrated VSD is used for display only; score tests compare samples within
their experimental batch, using the original (unadjusted) VSD and fixed scales.
No differences of VSD values are described as log2 fold changes.
"""

import os

os.environ.setdefault("MPLBACKEND", "Agg")
import itertools
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data"
TAB = ROOT / "tables"
FIG = ROOT / "figures"
for folder in [TAB, FIG]:
    folder.mkdir(parents=True, exist_ok=True)
SAMPLES = [
    "F12",
    "B2",
    "B11",
    "B10",
    "C3",
    "E11",
    "B10_DMSO",
    "C3_DMSO",
    "E11_DMSO",
    "B10_XAV",
    "C3_XAV",
    "E11_XAV",
]
GROUPS = [SAMPLES[i : i + 3] for i in range(0, 12, 3)]
GROUP_NAMES = ["WT untreated", "KO untreated", "KO DMSO", "KO XAV"]
XLABELS = ["WT\nUT", "KO\nUT", "KO\nDMSO", "KO\nXAV"]
COLORS = ["#3977A8", "#B55552", "#CE8970", "#178F87"]
PANELS = {
    "TE / STB": "MUC15 ERVW-1 ERVV-1 HOPX ERVV-2 H19 HTRA4 ERVFRD-1 CDX2 PGF STS CEBPA LAMA1".split(),
    "Primitive endoderm": "DAB2 LIFR BMP6 GAB2 GATA4 GATA6 PDGFRA SOX17 FOXA2 APOA1 HNF4A".split(),
    "Core pluripotency": "POU5F1 NANOG SOX2 DPPA4".split(),
    "WNT response": "AXIN2 DKK1 SP5 NKD1 NOTUM APCDD1".split(),
    "Primed state": "DNMT3A DNMT3B".split(),
    "Naive state": "DNMT3L DPPA3 KLF17".split(),
}
PRIMARY = list(PANELS)[:3]
REPRESENTATIVES = ["CDX2", "ERVW-1", "GATA6", "SOX17", "POU5F1", "NANOG"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "axes.titleweight": "bold",
        "axes.linewidth": 0.65,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "lines.linewidth": 0.8,
    }
)


def bh(values):
    a = np.array(values, dtype=float)
    ok = np.isfinite(a)
    out = np.full(len(a), np.nan)
    if ok.any():
        out[ok] = multipletests(a[ok], method="fdr_bh")[1]
    return out


def exact_paired(delta):
    signs = np.array(list(itertools.product([-1, 1], repeat=len(delta))))
    null = (signs * np.asarray(delta)).mean(1)
    return float(np.mean(np.abs(null) >= abs(np.mean(delta)) - 1e-12))


def exact_unpaired(a, b):
    pool = np.r_[a, b]
    observed = abs(np.mean(b) - np.mean(a))
    null = []
    for idx in itertools.combinations(range(6), 3):
        mask = np.zeros(6, dtype=bool)
        mask[list(idx)] = True
        null.append(abs(pool[mask].mean() - pool[~mask].mean()))
    return float(np.mean(np.array(null) >= observed - 1e-12))


def compare(a, b, paired=False):
    a, b = np.asarray(a), np.asarray(b)
    effect = b.mean() - a.mean()
    if paired:
        d = b - a
        se = stats.sem(d)
        df = 2
        p = stats.ttest_rel(b, a).pvalue
        exact = exact_paired(d)
    else:
        va = np.var(a, ddof=1) / len(a)
        vb = np.var(b, ddof=1) / len(b)
        se = np.sqrt(va + vb)
        df = (va + vb) ** 2 / (va**2 / 2 + vb**2 / 2)
        p = stats.ttest_ind(b, a, equal_var=False).pvalue
        exact = exact_unpaired(a, b)
    half = stats.t.ppf(0.975, df) * se
    return {
        "difference": effect,
        "SE": se,
        "df": df,
        "CI95_low": effect - half,
        "CI95_high": effect + half,
        "pvalue": p,
        "exact_pvalue": exact,
    }


def fmtp(q):
    if not np.isfinite(q):
        return "NA"
    return "{:.1e}".format(q) if q < 0.001 else "{:.3f}".format(q)


def save(fig, stem):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(FIG / (stem + "." + ext), dpi=600 if ext == "png" else 300)


def plot_groups(ax, values, title="", ylabel="", stat_text=None, compact=False):
    values = np.asarray(values).reshape(4, 3)
    for j in range(3):
        ax.plot(
            [2 + [-0.13, 0, 0.13][j], 3 + [-0.13, 0, 0.13][j]],
            values[2:4, j],
            color="#ABAFB3",
            lw=0.7,
            zorder=1,
        )
    for i, y in enumerate(values):
        ax.errorbar(
            i,
            y.mean(),
            yerr=np.std(y, ddof=1),
            fmt="_",
            markersize=13,
            color=COLORS[i],
            capsize=3,
            lw=1,
            zorder=2,
        )
        for j, val in enumerate(y):
            ax.scatter(
                i + [-0.13, 0, 0.13][j],
                val,
                s=23 if not compact else 19,
                marker=["o", "s", "^"][j],
                color=COLORS[i],
                edgecolor="white",
                linewidth=0.35,
                zorder=3,
            )
    ax.set_xticks(range(4))
    ax.set_xticklabels(XLABELS)
    ax.set_xlim(-0.48, 3.48)
    ax.set_ylabel(ylabel)
    ax.set_title(
        title, pad=27 if stat_text else 7, fontstyle="italic" if title in v.index else "normal"
    )
    if stat_text:
        ax.text(
            0.5,
            1.025,
            stat_text,
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=6.6,
            color="#454545",
        )
    ax.axvline(1.5, color="#D1D5D8", ls=(0, (2, 3)), lw=0.7)
    lo, hi = np.min(values), np.max(values)
    span = max(hi - lo, 0.1)
    means = values.mean(1)
    sd = values.std(1, ddof=1)
    ax.set_ylim(
        min(lo, np.min(means - sd)) - 0.12 * span, max(hi, np.max(means + sd)) + 0.16 * span
    )


v = pd.read_csv(INPUT / "Integrated_vsd_counts_Stringent.csv", index_col=0)[SAMPLES]
u = pd.read_csv(INPUT / "Merged_exp_DESeq_vsd_Stringent.csv", index_col=0)[SAMPLES]
assert v.index.is_unique and v.index.equals(u.index)
assert np.isfinite(v.values).all() and np.isfinite(u.values).all()
metadata = pd.DataFrame(
    {
        "sample": SAMPLES,
        "cell_line": [x.split("_")[0] for x in SAMPLES],
        "genotype": ["WT"] * 3 + ["KO"] * 9,
        "treatment": ["untreated"] * 6 + ["DMSO"] * 3 + ["XAV"] * 3,
        "batch": ["Exp2"] * 6 + ["Exp3"] * 6,
        "day": [10] * 12,
    }
)
metadata.to_csv(TAB / "sample_metadata.csv", index=False)
coverage = []
for panel, genes in PANELS.items():
    for gene in genes:
        coverage.append(
            {
                "panel": panel,
                "gene": gene,
                "available": gene in v.index,
                "source": "Study marker panels"
                if panel != "WNT response"
                else "Literature-curated canonical WNT response panel",
                "primary": panel in PRIMARY,
            }
        )
pd.DataFrame(coverage).to_csv(TAB / "gene_set_definitions.csv", index=False)
assert all(g in v.index for p in PRIMARY for g in PANELS[p])
center = v.mean(1)
scale = v.std(1, ddof=1)
assert (scale.loc[list(set(sum(PANELS.values(), [])))] > 0).all()
z = v.sub(center, axis=0).div(scale, axis=0)
zu = u.sub(center, axis=0).div(scale, axis=0)
score = pd.DataFrame({p: z.loc[g].mean(0) for p, g in PANELS.items()}).T
score_unadjusted = pd.DataFrame({p: zu.loc[g].mean(0) for p, g in PANELS.items()}).T
score.to_csv(TAB / "gene_set_scores_integrated_vsd.csv", index_label="panel")
score_unadjusted.to_csv(TAB / "gene_set_scores_unadjusted_vsd.csv", index_label="panel")
pd.DataFrame({"center": center, "SD": scale}).loc[
    list(dict.fromkeys(sum(PANELS.values(), [])))
].to_csv(TAB / "gene_score_scaling.csv", index_label="gene")
rows = []
for panel in PANELS:
    values = score_unadjusted.loc[panel].values.reshape(4, 3)
    for name, ia, ib, paired in [("KO_vs_WT", 0, 1, False), ("XAV_vs_DMSO", 2, 3, True)]:
        rows.append(
            dict(
                panel=panel,
                contrast=name,
                n_genes=len(PANELS[panel]),
                test="paired t" if paired else "Welch t",
                **compare(values[ia], values[ib], paired),
            )
        )
st = pd.DataFrame(rows)
st["qvalue"] = np.nan
for is_primary in [True, False]:
    mask = st.panel.isin(PRIMARY) == is_primary
    st.loc[mask, "qvalue"] = bh(st.loc[mask, "pvalue"])
st["family"] = np.where(
    st.panel.isin(PRIMARY), "primary: 3 panels x 2 contrasts", "secondary: 3 panels x 2 contrasts"
)
st.to_csv(TAB / "gene_set_statistics.csv", index=False)
sig = st.set_index(["panel", "contrast"])


def panel_K(fig, axes):
    for ax, panel in zip(axes, PRIMARY):
        a = sig.loc[(panel, "KO_vs_WT")]
        b = sig.loc[(panel, "XAV_vs_DMSO")]
        text = "KO q={}   |   XAV q={}".format(fmtp(a.qvalue), fmtp(b.qvalue))
        plot_groups(
            ax,
            score.loc[panel],
            panel + " ({})".format(len(PANELS[panel])),
            "Mean gene z score",
            text,
        )


def gene_annotation(g):
    if g not in de.index:
        raise KeyError(g)
    a, b = de.loc[g, "padj_ko"], de.loc[g, "padj_xav"]
    return "KO FDR={}   |   XAV FDR={}".format(fmtp(a), fmtp(b))


def panel_L(fig, axes):
    for ax, gene in zip(np.ravel(axes), REPRESENTATIVES):
        plot_groups(ax, v.loc[gene], gene, "Integrated VSD", gene_annotation(gene), compact=True)


def read_count_table(name):
    t = pd.read_csv(TAB / name)
    # Stable interface from the R pipeline.
    assert "symbol" in t and "log2FoldChange" in t
    return t.set_index("symbol")


ko = read_count_table("count_model_ko.csv")
xav = read_count_table("count_model_xav.csv")
de = ko.join(xav, lsuffix="_ko", rsuffix="_xav", how="inner")


# Figures 4H and 4L share the expression scale and count-model annotations.
fig, axes = plt.subplots(1, 2, figsize=(5.6, 3.0))
for ax, gene in zip(axes, ["AXIN2", "DKK1"]):
    plot_groups(ax, v.loc[gene], gene, "Integrated VSD", gene_annotation(gene))
fig.subplots_adjust(left=0.11, right=0.98, bottom=0.18, top=0.78, wspace=0.35)
save(fig, "Figure_4H_WNT_targets")
plt.close(fig)

markers = ["AXIN2", "DKK1"] + REPRESENTATIVES
de.loc[markers, ["padj_ko", "padj_xav"]].to_csv(TAB / "marker_DESeq2_FDR.csv")
v.loc[markers].to_csv(TAB / "marker_expression_integrated_vsd.csv", index_label="gene")
u.loc[markers].to_csv(TAB / "marker_expression_unadjusted_vsd.csv", index_label="gene")

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.85))
panel_K(fig, axes)
fig.subplots_adjust(left=0.07, right=0.99, bottom=0.22, top=0.73, wspace=0.48)
fig.text(0.01, 0.92, "K", weight="bold", fontsize=13)
fig.text(
    0.5,
    0.035,
    "UT denotes untreated cells. Points show individual lines (n = 3 per group) with mean ± SD. Lines connect DMSO/XAV pairs.",
    ha="center",
    fontsize=7,
)
save(fig, "Figure_4K_gene_set_scores")
plt.close(fig)
fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.65))
panel_L(fig, axes)
fig.subplots_adjust(left=0.07, right=0.99, bottom=0.14, top=0.84, wspace=0.5, hspace=1.05)
fig.text(0.01, 0.95, "L", weight="bold", fontsize=13)
fig.text(
    0.5,
    0.025,
    "Points show individual lines with mean ± SD. Labels give count-model FDRs.",
    ha="center",
    fontsize=7,
)
save(fig, "Figure_4L_representative_genes")
plt.close(fig)

# Figure 4I uses the adjusted matrix. The other panel shows the input to batch adjustment.
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
pca_rows = []
for ax, mat, label in zip(axes, [u, v], ["Before batch adjustment", "After batch adjustment"]):
    centered = mat.values.T - mat.values.T.mean(0)
    uu, ss, vv = np.linalg.svd(centered, full_matrices=False)
    pc = uu[:, :2] * ss[:2]
    variance = ss**2 / np.sum(ss**2) * 100
    for k in range(12):
        ax.scatter(pc[k, 0], pc[k, 1], color=COLORS[k // 3], marker=["o", "s", "^"][k % 3], s=26)
        pca_rows.append(
            {
                "matrix": label,
                "sample": SAMPLES[k],
                "PC1": pc[k, 0],
                "PC2": pc[k, 1],
                "PC1_variance_percent": variance[0],
                "PC2_variance_percent": variance[1],
            }
        )
    ax.set_xlabel("PC1 ({:.1f}%)".format(variance[0]))
    ax.set_ylabel("PC2 ({:.1f}%)".format(variance[1]))
    ax.set_title(label)
    ax.margins(0.25)
fig.legend(
    [Line2D([0], [0], marker="o", lw=0, color=c) for c in COLORS],
    GROUP_NAMES,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.08),
    ncol=4,
    frameon=False,
)
fig.text(
    0.5,
    0.025,
    "Circles show F12 and B10, squares B2 and C3, and triangles B11 and E11.",
    ha="center",
    fontsize=6.5,
)
fig.subplots_adjust(left=0.09, right=0.98, bottom=0.27, top=0.85, wspace=0.4)
save(fig, "Figure_4I_PCA")
plt.close(fig)
pd.DataFrame(pca_rows).to_csv(TAB / "PCA_coordinates.csv", index=False)
