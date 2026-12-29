"""Export the single-cell plot components for Figures 4A-D and 5A-E, G-I."""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns

from primed_wilcoxon import FEATURES, OUTPUT, load_cells, primed_mask

DOT_PANELS = {
    "Pluripotency": ["POU5F1", "NANOG", "SOX2", "DNMT3B", "SFRP2"],
    "Naive": ["DPPA3", "DUSP16", "KLF17", "SUSD2", "DNMT3L"],
    "Extraembryonic": ["GATA4", "GATA6", "FOXA2", "GATA3", "KRT8"],
}
# Upper color bounds from the full source plots, before assembly and cropping.
MAPS = {
    "5D": {"CDX2": 1.25, "GATA3": 2.5, "GATA2": 2, "HAND1": 1.7},
    "5E": {"GATA4": 2.7, "GATA6": 2.7, "PDGFRA": 2.2, "SOX17": 1.8},
    "5G": {"BMP4": 2.2, "FGFR1": 3},
    "5I": {"ID2": 2.2, "ID3": 2.2, "ID4": 2.2, "FOXA2": 2, "NODAL": 2},
}
DEST = OUTPUT / "plots"


def finish(name):
    fig = plt.gcf()
    if fig.axes[0].name == "3d":
        # Leave space for the DC4 axis label beside the color scale or legend.
        if len(fig.axes) > 1:
            scale = fig.axes[-1]
            box = scale.get_position()
            scale.set_axes_locator(None)
            scale.set_position([box.x0 + 0.14, box.y0, box.width, box.height])
        legend = fig.axes[0].get_legend()
        if legend is not None:
            legend.set_bbox_to_anchor((1.19, 0.5))
    fig.savefig(DEST / f"{name}.pdf", bbox_inches="tight", dpi=300)
    plt.close("all")
    print(name, flush=True)


def markers(cells):
    # Map numeric labels to categorical strings for consistent Scanpy rendering.
    cells.obs["leiden_0.1"] = pd.Categorical(
        cells.obs["leiden_0.1"].astype(str), categories=["1", "2", "3"]
    )
    if cells.obs["leiden_0.1"].isna().any():
        raise ValueError("Expected the original three cluster labels in leiden_0.1.")
    palette = {"WT": "#ffb100", "SALL2KO": "#ff006a"}
    sc.pl.umap(cells, color="Sample", palette=palette, size=10, show=False)
    finish("Figure_4A_sample")
    sc.pl.umap(cells, color="leiden_0.1", size=2, show=False)
    finish("Figure_4B_clusters")
    tables = []
    for title, genes in DOT_PANELS.items():
        plot = sc.pl.dotplot(
            cells,
            genes,
            groupby="leiden_0.1",
            swap_axes=True,
            vmin=0,
            vmax=2,
            dot_min=0,
            dot_max=1,
            mean_only_expressed=True,
            use_raw=False,
            return_fig=True,
            show=False,
        )
        plot.savefig(DEST / f"Figure_4C_{title}.pdf")
        plt.close("all")
        for cluster in plot.dot_size_df.index:
            for gene in genes:
                tables.append(
                    [
                        gene,
                        cluster,
                        plot.dot_size_df.loc[cluster, gene],
                        plot.dot_color_df.loc[cluster, gene],
                    ]
                )
    pd.DataFrame(
        tables, columns=["gene", "cluster", "fraction_positive", "mean_among_positive"]
    ).to_csv(OUTPUT / "Figure_4C_dots.csv", index=False)
    for gene in FEATURES:
        sc.pl.umap(
            cells, color=gene, use_raw=False, size=20, cmap="inferno", vmin=1, vmax=2.5, show=False
        )
        finish("Figure_4D_" + gene)
    expr = cells[primed_mask(cells), FEATURES].to_df()
    expr["Sample"] = cells.obs.loc[expr.index, "Sample"]
    fig, axes = plt.subplots(1, len(FEATURES), figsize=(11, 3.4))
    for ax, gene in zip(axes, FEATURES):
        sns.violinplot(
            data=expr,
            x="Sample",
            y=gene,
            hue="Sample",
            order=list(palette),
            hue_order=list(palette),
            palette=palette,
            inner=None,
            legend=False,
            ax=ax,
        )
        ax.set(ylabel="", xlabel="", title=gene)
    axes[0].set_ylabel("Normalized expression")
    sns.despine(fig)
    fig.tight_layout()
    finish("Figure_4D_violins")


def trajectories(cells):
    assignment = pd.read_csv(OUTPUT / "Figure_5C_clusters.csv", index_col="cell", dtype=str)
    labels = assignment["leiden_0.7"].reindex(cells.obs_names)
    if labels.isna().any() or not labels.index.is_unique:
        raise ValueError("The saved cluster assignments do not match this checkpoint.")
    cells.obs["leiden_0.7"] = pd.Categorical(labels)
    for key, panel in [("dpt_pseudotime", "5A"), ("leiden_0.7", "5C")]:
        for dim, components in [("2d", "2,4"), ("3d", "2,3,4")]:
            sc.pl.diffmap(cells, color=key, components=[components], projection=dim, show=False)
            finish(f"Figure_{panel}_{dim}")
    for gene, high in [("DPPA3", 4), ("DNMT3B", 2.5), ("LGR4", 2.5)]:
        sc.pl.diffmap(
            cells,
            color=gene,
            components=["2,3,4"],
            projection="3d",
            use_raw=False,
            cmap="inferno",
            vmin=0,
            vmax=high,
            show=False,
        )
        finish(f"Figure_5B_{gene}")
    for panel, genes in MAPS.items():
        for gene, high in genes.items():
            sc.pl.diffmap(
                cells,
                color=gene,
                components=["2,4"],
                use_raw=False,
                cmap="inferno",
                size=300,
                vmax=high,
                show=False,
            )
            finish(f"Figure_{panel}_{gene}")
    for gene, high in MAPS["5G"].items():
        sc.pl.pca(cells, color=gene, use_raw=False, size=30, cmap="inferno", vmax=high, show=False)
        finish(f"Figure_5H_{gene}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", choices=["4", "5", "both"], default="both")
    args = parser.parse_args()
    DEST.mkdir(exist_ok=True, parents=True)
    sc.set_figure_params(dpi=100, dpi_save=300, facecolor="white", vector_friendly=True)
    cells = load_cells()
    if args.figure in ("4", "both"):
        markers(cells)
    if args.figure in ("5", "both"):
        trajectories(cells)
