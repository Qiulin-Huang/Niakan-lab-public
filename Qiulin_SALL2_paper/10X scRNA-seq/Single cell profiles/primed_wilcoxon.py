"""Figure 4D. Compare cells in the two partially primed clusters."""

import os
from pathlib import Path

import scanpy as sc

BASE = Path(__file__).resolve().parent
SHARED = os.environ.get("SALL2_INPUT_ROOT")
INPUT = Path(SHARED) / "Single cell profiles" if SHARED else BASE / "inputs"
OUTPUT = BASE / "results"
FEATURES = ["LGR4", "TCF4", "CCND1", "ARHGEF12", "CD44"]


def load_cells():
    adata = sc.read_h5ad(INPUT / "Concat_SALL2KO_WT_savepoint3.h5ad")
    if not adata.var_names.is_unique or not adata.obs_names.is_unique:
        raise ValueError("Gene and cell identifiers must be unique.")
    if "leiden_0.4" not in adata.obs or "Sample" not in adata.obs:
        raise ValueError("Expected the original labeled checkpoint.")
    return adata


def primed_mask(adata):
    # The original checkpoint uses numeric labels. Accommodate string exports.
    return adata.obs["leiden_0.4"].astype(str).isin(["1", "2"])


def compare(adata):
    subset = adata[primed_mask(adata)].copy()
    n = subset.obs["Sample"].value_counts()
    if len(n) != 2 or n.min() < 2 or "SALL2KO" not in n:
        raise ValueError("Expected mutant and control samples in the partially primed subset.")
    print("Cells in the comparison", n.to_dict(), flush=True)
    sc.tl.rank_genes_groups(
        subset,
        groupby="Sample",
        method="wilcoxon",
        reference="rest",
        corr_method="benjamini-hochberg",
        tie_correct=False,
        use_raw=False,
    )
    stats = sc.get.rank_genes_groups_df(subset, group="SALL2KO")
    OUTPUT.mkdir(exist_ok=True)
    stats.to_csv(OUTPUT / "primed_wilcoxon.csv", index=False)
    stats.set_index("names").loc[FEATURES].to_csv(OUTPUT / "Figure_4D_WNT.csv")
    n.to_csv(OUTPUT / "Figure_4D_cell_counts.csv", header=["cells"])


if __name__ == "__main__":
    compare(load_cells())
