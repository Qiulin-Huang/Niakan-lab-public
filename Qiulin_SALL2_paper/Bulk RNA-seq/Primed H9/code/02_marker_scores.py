"""Mean log2 normalized expression centered within each study for Figure S4F."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "tables"


def norm(study):
    expr = pd.read_csv(TAB / f"{study}_normalized_counts.csv")
    cols = [c for c in expr if c not in ["gene_id", "gene_symbol"]]
    expr["mean_for_mapping"] = expr[cols].mean(axis=1)
    expr = (
        expr[expr.gene_symbol.notna()]
        .sort_values(["mean_for_mapping", "gene_id"], ascending=[False, True])
        .drop_duplicates("gene_symbol")
    )
    return expr.set_index("gene_symbol")[cols]


# Use the same four prespecified panels as in the day-10 analysis.
PANELS = {
    "TE / STB": "MUC15 ERVW-1 ERVV-1 HOPX ERVV-2 H19 HTRA4 ERVFRD-1 CDX2 PGF STS CEBPA LAMA1".split(),
    "Primitive endoderm": "DAB2 LIFR BMP6 GAB2 GATA4 GATA6 PDGFRA SOX17 FOXA2 APOA1 HNF4A".split(),
    "Core pluripotency": "POU5F1 NANOG SOX2 DPPA4".split(),
    "WNT response": "AXIN2 DKK1 SP5 NKD1 NOTUM APCDD1".split(),
}


def main():
    expr = {study: norm(study) for study in ["primed", "day10"]}
    common = set(expr["primed"].index) & set(expr["day10"].index)
    scores = []
    for panel, markers in PANELS.items():
        genes = [g for g in markers if g in common]
        if len(genes) < 2:
            raise ValueError("Insufficient shared genes for " + panel)
        for study, x in expr.items():
            wt = [c for c in x if "Control" in c or c in ["F12", "B2", "B11"]]
            if len(wt) != 3 or len(x.columns) != 6:
                raise ValueError("Expected three controls and three targeted clones per study")
            values = np.log2(x.loc[genes] + 1).mean(axis=0)
            baseline = values[wt].mean()
            for sample, value in values.items():
                scores.append(
                    dict(
                        study=study,
                        panel=panel,
                        sample=sample,
                        genotype="WT" if sample in wt else "KO",
                        n_genes=len(genes),
                        genes="|".join(genes),
                        score_uncentered=value,
                        score=value - baseline,
                    )
                )
    pd.DataFrame(scores).to_csv(TAB / "marker_panel_sample_scores.csv", index=False)


if __name__ == "__main__":
    main()
