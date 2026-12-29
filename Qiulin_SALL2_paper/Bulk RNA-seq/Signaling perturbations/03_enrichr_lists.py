"""Write the five gene lists used for Figure S7B. No web requests are made."""

from pathlib import Path
import csv

TABLES = Path(__file__).resolve().parent / "tables"
OUT = TABLES / "enrichr"
# These identifiers retain the original contrast numbers in the input notebook.
CONTRASTS = {
    1: "E6+TGFb_control_vs_E6+TGFb+FGF2_control",
    4: "E8+A83_control_vs_E8_control",
    8: "E8_knockout_vs_E8_control",
    10: "E8+A83_knockout_vs_E8_knockout",
    12: "E6+TGFb_knockout_vs_E6+TGFb+FGF2_knockout",
}


def export(number, name):
    with (TABLES / f"{name}_df.csv").open(encoding="utf-8-sig", newline="") as stream:
        genes = []
        for row in csv.DictReader(stream):
            # The input list filter uses nominal gene-level p values.
            if row["pvalue"] in {"", "NA"} or row["log2FoldChange"] in {"", "NA"}:
                continue
            symbol = row["GeneID"]
            if (
                float(row["pvalue"]) < 0.05
                and float(row["log2FoldChange"]) > 0
                and symbol
                and " " not in symbol
            ):
                genes.append(symbol)
    with (OUT / f"{number}_{name}_significant_up_genes.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        csv.writer(handle).writerows([gene] for gene in genes)
    print(name, len(genes))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for number, contrast in CONTRASTS.items():
        export(number, contrast)
