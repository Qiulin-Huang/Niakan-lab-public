"""Calculate the lower- versus upper-branch ranking and Figure 5F enrichment."""

import argparse
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gseapy as gp
import pandas as pd
import scanpy as sc

from primed_wilcoxon import INPUT, OUTPUT, load_cells

CLUSTERS = "leiden_0.7"
RANKS = OUTPUT / "cluster_7_vs_8.csv"
TERMS = ["PID_HNF3A_PATHWAY", "PID_HNF3B_PATHWAY", "PID_BMP_PATHWAY"]


def rank_branches():
    cells = load_cells()
    # The checkpoint contains the original graph. The 0.7 partition is computed on it.
    sc.tl.leiden(cells, resolution=0.7, random_state=0, key_added=CLUSTERS)
    clusters = cells.obs[CLUSTERS]
    clusters.to_csv(OUTPUT / "Figure_5C_clusters.csv", index_label="cell")
    subset = cells[clusters.isin(["7", "8"])].copy()
    sizes = subset.obs[CLUSTERS].value_counts().to_dict()
    if sizes != {"7": 792, "8": 779}:
        raise ValueError(f"Check the input graph and Leiden versions. Branch sizes are {sizes}.")
    print("Branch sizes", sizes, flush=True)
    sc.tl.rank_genes_groups(
        subset,
        groupby=CLUSTERS,
        method="wilcoxon",
        reference="rest",
        corr_method="benjamini-hochberg",
        tie_correct=False,
        use_raw=False,
    )
    for group, other in [("7", "8"), ("8", "7")]:
        stats = sc.get.rank_genes_groups_df(subset, group=group)
        stats.to_csv(OUTPUT / f"cluster_{group}_vs_{other}.csv", index=False)


def enrich():
    # Read the exported table to preserve the precision used for ranking in the notebook.
    res = pd.read_csv(RANKS).dropna(subset=["logfoldchanges"])
    ranking = (
        res.sort_values(by="logfoldchanges", ascending=False).set_index("names").logfoldchanges
    )
    if not ranking.index.is_unique or ranking.index.hasnans:
        raise ValueError("Use one gene identifier per row.")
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
    report = result.res2d
    report.to_csv(OUTPUT / "Figure_5F_all_C2.csv", index=False)
    report.set_index("Term").loc[TERMS].to_csv(OUTPUT / "Figure_5F_selected.csv")
    result.plot(terms=TERMS, figsize=(8, 5), ofname=str(OUTPUT / "Figure_5F.pdf"))
    plt.close("all")
    print("C2 sets tested", len(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enrichment-only", action="store_true", help="Reuse cluster_7_vs_8.csv.")
    args = parser.parse_args()
    OUTPUT.mkdir(exist_ok=True)
    if not args.enrichment_only:
        rank_branches()
    enrich()
