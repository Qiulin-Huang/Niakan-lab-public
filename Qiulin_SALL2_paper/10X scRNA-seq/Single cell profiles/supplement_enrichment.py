"""Recompute the three preranked enrichment analyses in Figure S5D."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gseapy as gp
import pandas as pd
import scanpy as sc

from primed_wilcoxon import INPUT, OUTPUT, load_cells


BULK = Path(__file__).resolve().parents[2] / "Bulk RNA-seq" / "Priming time course" / "tables"
DEST = OUTPUT / "S5D"
TERMS = [
    "KEGG_PPAR_SIGNALING_PATHWAY",
    "KEGG_MEDICUS_REFERENCE_BMP_SIGNALING_PATHWAY",
    "KEGG_MEDICUS_REFERENCE_ITGA_B_TALIN_VINCULIN_SIGNALING_PATHWAY",
    "KEGG_MEDICUS_REFERENCE_GF_RTK_RAS_ERK_SIGNALING_PATHWAY",
    "KEGG_HEDGEHOG_SIGNALING_PATHWAY",
    "KEGG_MEDICUS_REFERENCE_GF_RTK_PI3K_SIGNALING_PATHWAY",
    "KEGG_MEDICUS_REFERENCE_WNT_SIGNALING_MODULATION_LGR_RSPO",
    "KEGG_TGF_BETA_SIGNALING_PATHWAY",
]


def rank_cells():
    cells = load_cells()
    cells.obs["leiden_0.1"] = pd.Categorical(cells.obs["leiden_0.1"].astype(str))
    if set(cells.obs["leiden_0.1"]) != {"1", "2", "3"} or set(cells.obs["Sample"]) != {"WT", "SALL2KO"}:
        raise ValueError("Use the labeled checkpoint with three clusters at resolution 0.1.")
    for name, groupby, target in [
        ("all_cells", "Sample", "SALL2KO"),
        ("differentiating", "leiden_0.1", "3"),
    ]:
        print("Ranking", name, flush=True)
        sc.tl.rank_genes_groups(
            cells,
            groupby=groupby,
            method="wilcoxon",
            reference="rest",
            corr_method="benjamini-hochberg",
            tie_correct=False,
            use_raw=False,
        )
        sc.get.rank_genes_groups_df(cells, group=target).to_csv(
            DEST / f"{name}_rank.csv", index=False
        )


def enrichment(name, path, gene, effect):
    df = pd.read_csv(path).dropna(subset=[effect])
    ranking = df.sort_values(by=effect, ascending=False).set_index(gene)[effect]
    if not ranking.index.is_unique or ranking.index.hasnans:
        raise ValueError(f"Expected unique gene labels in {path}")
    print("Testing", name, len(ranking), "genes", flush=True)
    result = gp.prerank(
        rnk=ranking,
        gene_sets=str(INPUT / "c2.all.v2025.1.Hs.symbols.gmt"),
        permutation_num=1000,
        seed=123,
        min_size=15,
        max_size=500,
        weight=1.0,
        ascending=False,
        outdir=None,
    )
    results = result.res2d
    results.to_csv(DEST / f"{name}_report.csv", index=False)
    results.set_index("Term").loc[TERMS].to_csv(DEST / f"{name}_selected.csv")
    result.plot(terms=TERMS, ofname=str(DEST / f"{name}_selected.pdf"))
    plt.close("all")
    print(name, len(results), "gene sets", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk", type=Path, default=BULK / "Day10_Guided_DEG.csv",
                        help="Day-10 guided mutant vs control table from the time-course workflow")
    parser.add_argument("--enrichment-only", action="store_true", help="Reuse both single-cell rankings")
    args = parser.parse_args()
    if not args.bulk.is_file():
        parser.error(f"Run the priming time-course count models first or provide --bulk. Missing {args.bulk}")
    DEST.mkdir(parents=True, exist_ok=True)
    if not args.enrichment_only:
        rank_cells()
    enrichment("bulk", args.bulk, "GeneID", "log2FoldChange")
    for name in ["all_cells", "differentiating"]:
        enrichment(name, DEST / f"{name}_rank.csv", "names", "logfoldchanges")


if __name__ == "__main__":
    main()
