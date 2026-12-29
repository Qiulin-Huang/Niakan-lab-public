"""Preranked enrichment for the guided day-10 mutant/control comparison in Figure 3F."""

import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gseapy as gp
import pandas as pd

BASE = Path(__file__).resolve().parent
shared = os.environ.get("SALL2_INPUT_ROOT")
INPUTS = Path(shared) / "Priming time course" if shared else BASE / "inputs"
TABLES = BASE / "tables"
FIGURES = BASE / "figures"

# Displayed subsets are selected only after testing the whole collection.
PLACENTA = [
    "DESCARTES_MAIN_FETAL_SYNCYTIOTROPHOBLASTS_AND_VILLOUS_CYTOTROPHOBLASTS",
    "DESCARTES_MAIN_FETAL_EXTRAVILLOUS_TROPHOBLASTS",
    "DESCARTES_FETAL_PLACENTA_SYNCYTIOTROPHOBLASTS_AND_VILLOUS_CYTOTROPHOBLASTS",
    "DESCARTES_FETAL_PLACENTA_EXTRAVILLOUS_TROPHOBLASTS",
    "DESCARTES_FETAL_PLACENTA_SMOOTH_MUSCLE_CELLS",
]
BLASTOCYST = ["PRE_HUMAN_BLASTOCYST", "TE_HUMAN_BLASTOCYST", "EPI_HUMAN_BLASTOCYST"]


def run():
    FIGURES.mkdir(exist_ok=True)
    results = pd.read_csv(TABLES / "Day10_Guided_DEG.csv")
    results = results.dropna(subset=["log2FoldChange"]).sort_values(
        "log2FoldChange", ascending=False
    )
    ranking = results.set_index("GeneID").log2FoldChange
    if not ranking.index.is_unique or ranking.index.hasnans:
        raise ValueError("Expected one unique gene label per row.")
    ranking.to_csv(TABLES / "Figure_3F_ranking.csv")
    for name, gmt, terms in (
        ("Cell_types", "c8.all.v2024.1.Hs.symbols.gmt", PLACENTA),
        ("Blastocyst", "epi_TE_PrE_gene_sets.gmt", BLASTOCYST),
    ):
        result = gp.prerank(
            rnk=ranking.copy(),
            gene_sets=str(INPUTS / gmt),
            seed=123,
            permutation_num=1000,
            min_size=15,
            max_size=500,
            weight=1.0,
            ascending=False,
            outdir=None,
        )
        report = result.res2d
        report.to_csv(TABLES / f"Figure_3F_{name}.csv", index=False)
        missing = set(terms) - set(report.Term)
        if missing:
            raise ValueError(f"Missing terms in {name}: {sorted(missing)}")
        result.plot(terms=terms, figsize=(9, 5), ofname=str(FIGURES / f"Figure_3F_{name}.pdf"))
        plt.close("all")
        print(name, len(report), "sets tested,", len(terms), "shown")


if __name__ == "__main__":
    run()
