"""Draw Figures 5O and 5Q from the tested motifs or the archived named exports."""

import argparse
import csv
import math
import os
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
SHARED = os.environ.get("SALL2_INPUT_ROOT")
INPUT = Path(SHARED) / "Motif comparisons" if SHARED else HERE / "inputs"
OUT = HERE / "results"
PANELS = {
    "5O": (4, "BMP-responsive", {"FOS", "BATF", "JUND", "JUN", "TEAD1", "TEAD4", "TEAD2"}),
    "5Q": (1, "FGF-responsive", {"GATA4", "GATA6", "GATA5", "GSC", "HNF4A", "EOMES", "FOXA2", "TBXT"}),
}
COLORS = {False: "#1f77b4", True: "#ff7f0e"}
ZERO_DISPLAY = 1e-304


def read_points(source, cluster, targets):
    path = source / f"cluster{cluster}_motifs_5clusters_named.csv"
    points = []
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        for row in rows:
            # Original CSV exports have an unnamed first column.
            motif = (row.get("Motif_ID") or row.get("") or "").strip()
            if not motif or motif in seen:
                raise ValueError(f"Missing or duplicated motif ID in {path}")
            seen.add(motif)
            effect = float(row["avg_log2FC"])
            adjusted = float(row["p_val_adj"])
            if not math.isfinite(effect) or not 0 <= adjusted <= 1:
                raise ValueError(f"Invalid effect or adjusted p value for {motif}")
            # Seurat appends numeric suffixes to duplicated TF names.
            # Keep the versioned motif IDs separate in all labels.
            tf = re.sub(r"\.\d+$", "", row["tf_name"].strip())
            highlight = adjusted < 0.05 and abs(effect) >= 1
            label = f"{tf} ({motif})" if highlight and tf in targets else ""
            # Give exact zeros the same display height as in the archived plot.
            # The statistical results remain unchanged.
            height = -math.log10(ZERO_DISPLAY if adjusted == 0 else adjusted)
            points.append((effect, height, highlight, label))
    if not points:
        raise ValueError(f"No motifs in {path}")
    return points


def draw(ax, panel, state, points):
    x, y, highlights, _ = zip(*points)
    ax.scatter(x, y, s=15, c=[COLORS[flag] for flag in highlights],
               alpha=0.7, linewidths=0, zorder=2)
    right = max(x) * 1.06
    top = max(y) * 1.075
    ax.set_xlim(-0.03 * right, right)
    ax.set_ylim(-0.025 * top, top)
    ax.set_title(f"{panel}   {state}", loc="left", pad=12, fontsize=12, weight="bold")
    ax.set_xlabel("Seurat avg_log2FC", labelpad=6)
    ax.set_ylabel(r"$-\log_{10}$(adjusted p)", labelpad=4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    labels = sorted((p for p in points if p[3]), key=lambda p: (-p[1], -p[0]))
    if not labels:
        raise ValueError(f"Check the TF names for {panel}")
    for i, (xpos, ypos, _, label) in enumerate(labels):
        # Separate adjacent labels while retaining the point coordinates.
        level = 0.97 - i * 0.64 / max(1, len(labels) - 1)
        ax.annotate(label, xy=(xpos, ypos), xycoords="data",
                    xytext=(1.06, level), textcoords="axes fraction",
                    va="center", fontsize=8, annotation_clip=False,
                    arrowprops={"arrowstyle": "-", "color": "#546274", "lw": 0.6,
                                "shrinkA": 2, "shrinkB": 2}, zorder=1)
    print(panel, len(points), "motifs,", sum(highlights), "highlighted,", len(labels), "labeled")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archived", action="store_true", help="Read the original named CSVs in the input folder")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "axes.linewidth": 0.8})
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.3))
    fig.subplots_adjust(left=0.068, bottom=0.215, right=0.834, top=0.89, wspace=0.71)
    for ax, (panel, (cluster, state, targets)) in zip(axes, PANELS.items()):
        points = read_points(INPUT if args.archived else OUT, cluster, targets)
        draw(ax, panel, state, points)
    handles = [Line2D([], [], marker="o", color=COLORS[flag], linestyle="none",
                      markersize=6, alpha=0.8) for flag in (True, False)]
    fig.legend(handles, ["Adjusted p < 0.05 and |avg_log2FC| ≥ 1", "Other tested motifs"],
               loc="lower center", bbox_to_anchor=(0.5, 0.055), frameon=False, ncol=2)
    fig.text(0.5, 0.026, "In 5Q, adjusted p values exported as zero are shown at a height of 304.",
             ha="center", color="#465465", fontsize=8)
    suffix = "_archived" if args.archived else ""
    fig.savefig(OUT / f"Figure_5OQ{suffix}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
