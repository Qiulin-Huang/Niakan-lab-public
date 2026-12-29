"""Export the 50 cluster plots and the compact Figure S1E panel.

Expression and assignments are joined by gene identifier. Each plot has its
own vertical axis starting at zero. Stages are ordered categories.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
CORRECTED = HERE / "results"
STAGES = [
    "Morula",
    "Pre-implantation Epiblast",
    "9 dpf Epiblast",
    "10 dpf Epiblast",
    "12 dpf Epiblast",
    "14 dpf Epiblast",
    "Gastrulation Epiblast",
    "Primitive Streak",
    "Nascent Mesoderm",
]
STAGE_LABELS = [
    "Morula",
    "Pre-implantation epiblast",
    "9 dpf epiblast",
    "10 dpf epiblast",
    "12 dpf epiblast",
    "14 dpf epiblast",
    "Gastrulation epiblast",
    "Primitive streak",
    "Nascent mesoderm",
]
INK, MUTED = "#23333E", "#53636D"
TRACE, ACCENT = "#94AAB5", "#0E7184"
GRID, AXIS = "#DCE4E8", "#758791"
WIDTH, HEIGHT = 510.236220472441, 697.322834645669


def text(label, x, y, size=7.0, color=INK, bold=False, anchor="left", name=None):
    return dict(
        type="text",
        name=name or label,
        text=label,
        x=x,
        y=y,
        size=size,
        font="Arial-BoldMT" if bold else "ArialMT",
        color=color,
        anchor=anchor,
    )


def path(points, color, width=0.4, opacity=100, name="", fill=None, closed=False):
    return dict(
        type="path",
        name=name,
        points=points,
        stroke=color,
        strokeWidth=width,
        opacity=opacity,
        closed=closed,
        fill=fill,
    )


def ceiling_scale(value):
    """Round upward, providing >=4% vertical headroom for every individual TF."""
    if value <= 0:
        return 1.0
    target = value * 1.04
    power = 10 ** math.floor(math.log10(target))
    return next(
        m * power for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if m * power >= target - 1e-12
    )


def number(value):
    return format(value, ".4g")


def read_inputs(expression_path, cluster_path):
    with expression_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["GENE.ID", *STAGES]:
            raise ValueError("The input stage order/header differs from the original analysis")
        expression = {}
        for row in reader:
            gene = row["GENE.ID"]
            if gene in expression:
                raise ValueError(f"Duplicate expression gene: {gene}")
            values = [float(row[stage]) for stage in STAGES]
            if not all(math.isfinite(v) and v >= 0 for v in values):
                raise ValueError(f"Invalid expression values for {gene}")
            expression[gene] = values
    assignments = {}
    with cluster_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        for gene, cluster in reader:
            if gene in assignments:
                raise ValueError(f"Duplicate cluster gene: {gene}")
            assignments[gene] = int(cluster)
    if set(assignments) != set(expression):
        raise ValueError("Gene IDs differ between cluster map and expression table")
    if set(assignments.values()) != set(range(1, 51)):
        raise ValueError("Expected exactly the 50 original clusters")
    return {
        c: [(g, expression[g]) for g in expression if assignments[g] == c] for c in range(1, 51)
    }


def plot_items(cluster, members, left, top, width, height, compact):
    """Return all editable objects for one plot; y is measured down the page."""
    items = []
    n = len(members)
    if compact:
        title_size, tick_size = 8.0, 7.0
        plot_left, plot_top = left + 22, top + 13
        plot_right, plot_bottom = left + width - 3, top + height - 4
        items.append(
            text(
                f"Cluster {cluster:02d}",
                left + 1,
                top + 5.5,
                title_size,
                bold=True,
                name=f"Cluster {cluster:02d} title",
            )
        )
        items.append(
            text(f"n={n}", plot_right, top + 5.5, 7.0, color=MUTED, anchor="right", name="TF count")
        )
    else:
        title_size, tick_size = 15, 9
        plot_left, plot_top = left + 48, top + 56
        plot_right, plot_bottom = left + width - 20, top + height - 89
        items.append(text(f"Cluster {cluster:02d}", left + 18, top + 23, title_size, bold=True))
        items.append(
            text(
                f"{n} transcription factors",
                left + width - 18,
                top + 23,
                10,
                color=MUTED,
                anchor="right",
            )
        )
        items.append(
            text("Mean log1p expression (10,000/cell)", left + 18, top + 42, 10, color=MUTED)
        )
    ymax = ceiling_scale(max(max(values) for _, values in members))
    pw, ph = plot_right - plot_left, plot_bottom - plot_top
    xs = [plot_left + i * pw / 8 for i in range(9)]
    for proportion in (0.5, 1):
        yy = plot_bottom - proportion * ph
        items.append(
            path([[plot_left, yy], [plot_right, yy]], GRID, 0.3, name=f"Grid {proportion:g}")
        )
    for i, xx in enumerate(xs):
        items.append(
            path(
                [[xx, plot_bottom], [xx, plot_bottom + 1.7]], AXIS, 0.4, name=f"Stage {i + 1} tick"
            )
        )
    items.append(
        path(
            [[plot_left, plot_top], [plot_left, plot_bottom], [plot_right, plot_bottom]],
            AXIS,
            0.45,
            name="Axes",
        )
    )
    items.append(
        text(
            number(ymax),
            plot_left - 3,
            plot_top + 2.3,
            tick_size,
            color=MUTED,
            anchor="right",
            name="Y maximum",
        )
    )
    items.append(
        text(
            "0",
            plot_left - 3,
            plot_bottom + 2.3,
            tick_size,
            color=MUTED,
            anchor="right",
            name="Y zero",
        )
    )
    if not compact:
        items.append(
            text(
                number(ymax / 2),
                plot_left - 5,
                plot_top + ph / 2 + 3,
                tick_size,
                color=MUTED,
                anchor="right",
                name="Y midpoint",
            )
        )
    for gene, values in members:
        points = [[x, plot_bottom - v / ymax * ph] for x, v in zip(xs, values)]
        items.append(path(points, TRACE, 0.35 if compact else 0.65, 60, name=f"TF {gene}"))
    center = [mean(values[i] for _, values in members) for i in range(9)]
    items.append(
        path(
            [[x, plot_bottom - v / ymax * ph] for x, v in zip(xs, center)],
            ACCENT,
            1.05 if compact else 1.8,
            name="Cluster mean",
        )
    )
    if not compact:
        for i, xx in enumerate(xs):
            items.append(text(str(i + 1), xx, plot_bottom + 14, 9, anchor="center"))
        items.extend(stage_key(left + 18, top + height - 54, (width - 36) / 3, 9, 13))
        items.append(
            text(
                "Stages 3-6: in vitro epiblast. Categorical stage spacing.",
                left + 18,
                top + height - 7,
                8,
                color=MUTED,
            )
        )
    return items, ymax, center


def stage_key(x, y, col_width, size, leading):
    items = []
    for i, label in enumerate(STAGE_LABELS):
        col, row = divmod(i, 3)
        items.append(
            text(
                f"{i + 1}  {label}",
                x + col * col_width,
                y + row * leading,
                size,
                color=MUTED,
                name=f"Stage key {i + 1}",
            )
        )
    return items


def svg(scene):
    """Write real SVG <text> elements, never glyph paths or per-letter spans."""
    escape = lambda s: html.escape(str(s), quote=True)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{scene["width"]}pt" '
        f'height="{scene["height"]}pt" viewBox="0 0 {scene["width"]} {scene["height"]}">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]
    for group in scene["groups"]:
        parts.append(f'<g aria-label="{escape(group["name"])}">')
        for obj in group["items"]:
            if obj["type"] == "text":
                anchor = {"left": "start", "center": "middle", "right": "end"}[obj["anchor"]]
                weight = "bold" if "Bold" in obj["font"] else "normal"
                parts.append(
                    f'<text x="{obj["x"]:.5f}" y="{obj["y"]:.5f}" '
                    f'font-family="Arial, sans-serif" font-size="{obj["size"]}" '
                    f'font-weight="{weight}" text-anchor="{anchor}" '
                    f'fill="{obj["color"]}">{escape(obj["text"])}</text>'
                )
            else:
                tag = "polygon" if obj["closed"] else "polyline"
                points = " ".join(f"{x:.5f},{y:.5f}" for x, y in obj["points"])
                parts.append(
                    f'<{tag} points="{points}" stroke="{obj["stroke"]}" '
                    f'stroke-width="{obj["strokeWidth"]}" '
                    f'opacity="{obj["opacity"] / 100}" '
                    f'fill="{obj["fill"] or "none"}" '
                    f'stroke-linejoin="round" stroke-linecap="round">'
                    f"<title>{escape(obj['name'])}</title></{tag}>"
                )
        parts.append("</g>")
    return "\n".join([*parts, "</svg>"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--expression", type=Path, default=CORRECTED / "df_mean_expression_TFs_mbtx_corrected.tsv"
    )
    parser.add_argument(
        "--clusters",
        type=Path,
        default=CORRECTED / "MFuzz_kmean_cluster_TFs_only_50c_mbtx_corrected.csv",
    )
    parser.add_argument("--output", type=Path, default=HERE / "figures")
    args = parser.parse_args()
    clusters = read_inputs(args.expression, args.clusters)
    output = args.output.resolve()
    individual = output / "individual_svg"
    individual.mkdir(parents=True, exist_ok=True)
    total = sum(map(len, clusters.values()))
    scene = dict(width=WIDTH, height=HEIGHT, layer_name="E - TF expression dynamics", groups=[])
    header = [
        text("E", 6, 178, 13.5, bold=True, name="Panel letter E"),
        text("TF expression dynamics", 24, 178, 11.5, bold=True),
        text(f"50 clusters | {total:,} TFs", WIDTH - 7, 178, 8.5, color=MUTED, anchor="right"),
        text("Mean log1p expression (10,000/cell); y-ranges vary", 7, 192, 7.5, color=MUTED),
        path([[347, 189.5], [361, 189.5]], TRACE, 0.7, name="Individual TF legend swatch"),
        text("TF", 365, 192, 7.5, color=MUTED),
        path([[395, 189.5], [410, 189.5]], ACCENT, 1.1, name="Cluster mean legend swatch"),
        text("Cluster mean", 414, 192, 7.5, color=MUTED),
        path([[6, 199], [WIDTH - 6, 199]], GRID, 0.5, name="Panel header rule"),
    ]
    scene["groups"].append(dict(name="Panel E - Heading and legend", items=header))
    margin, col_gap, row_height, grid_top = 6.0, 8.0, 43.1, 206.0
    panel_width = (WIDTH - 2 * margin - 4 * col_gap) / 5
    metadata = {
        "tf_count": total,
        "stages": STAGES,
        "clusters": [],
        "y_axis": "Mean log-normalized expression",
        "summary": "Arithmetic mean of all TF expression values in each cluster",
        "normalization": "Corrected linear inputs; normalize to 10000 over common measured genes; natural log1p once; average all cells per stage",
        "analysis": "Recomputed k-means k=50, seed=20260917, nstart=100; new cluster labels sorted by peak stage",
        "excluded_features": "Genes absent from any source feature list excluded; never imputed as zero",
        "minimum_new_text_size_pt": 7.0,
        "source_sha256": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (args.expression, args.clusters)
        },
    }
    for cluster, members in clusters.items():
        row, col = divmod(cluster - 1, 5)
        left = margin + col * (panel_width + col_gap)
        top = grid_top + row * row_height
        items, ymax, center = plot_items(cluster, members, left, top, panel_width, row_height, True)
        if row == 9:
            for i in range(9):
                xx = left + 22 + i * (panel_width - 25) / 8
                items.append(
                    text(
                        str(i + 1),
                        xx,
                        top + row_height + 6.5,
                        7.0,
                        color=MUTED,
                        anchor="center",
                        name=f"Stage {i + 1} label",
                    )
                )
        scene["groups"].append(
            dict(name=f"Cluster {cluster:02d} ({len(members)} TFs)", items=items)
        )
        large_items, _, _ = plot_items(cluster, members, 0, 0, 450, 300, False)
        large_items += [
            path([[274, 39], [291, 39]], TRACE, 0.8, name="TF legend"),
            text("TF", 296, 42, 9, color=MUTED),
            path([[336, 39], [355, 39]], ACCENT, 1.8, name="Mean legend"),
            text("Cluster mean", 360, 42, 9, color=MUTED),
        ]
        standalone = dict(
            width=450, height=300, groups=[dict(name=f"Cluster {cluster:02d}", items=large_items)]
        )
        (individual / f"Cluster_{cluster:02d}.svg").write_text(svg(standalone), encoding="utf-8")
        metadata["clusters"].append(
            dict(
                cluster=cluster,
                tf_count=len(members),
                ymax=ymax,
                mean=center,
                genes=[g for g, _ in members],
            )
        )
    footer = [path([[6, 651], [WIDTH - 6, 651]], GRID, 0.5, name="Stage key rule")]
    footer.extend(stage_key(7, 663, 166, 7.0, 9.0))
    footer.append(
        text(
            "Stages 3-6: in vitro epiblast. dpf, days post-fertilization. n, TFs per cluster.",
            7,
            693,
            7.0,
            color=MUTED,
        )
    )
    scene["groups"].append(dict(name="Shared stage key", items=footer))
    for group in scene["groups"]:
        for item in group["items"]:
            if item["type"] == "path":
                if not all(0 <= x <= WIDTH and 0 <= y <= HEIGHT for x, y in item["points"]):
                    raise ValueError(f"Path outside artboard: {item['name']}")
            elif item["size"] < 7:
                raise ValueError(f"Text below readability floor: {item['name']}")
    (output / "scene.json").write_text(json.dumps(scene, indent=2), encoding="utf-8")
    (output / "plot_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    (output / "All_clusters_panel_E.svg").write_text(svg(scene), encoding="utf-8")
    print(f"Generated 50 individual SVGs and Illustrator scene: {total} TFs, 9 stages, 50 clusters")
    print(f"Output: {output}")


if __name__ == "__main__":
    main()
