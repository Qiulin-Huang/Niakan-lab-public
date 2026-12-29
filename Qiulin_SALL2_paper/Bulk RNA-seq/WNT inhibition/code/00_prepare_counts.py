"""Merge untreated day-10 and paired mutant DMSO/XAV count matrices."""

import os
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
shared = os.environ.get("SALL2_INPUT_ROOT")
INPUT = Path(shared) / "WNT inhibition" if shared else ROOT / "inputs"
DATA = ROOT / "data"
UNTREATED = ["F12", "B2", "B11", "B10", "C3", "E11"]
TREATED = ["B10_DMSO", "C3_DMSO", "E11_DMSO", "B10_XAV", "C3_XAV", "E11_XAV"]
# The six columns used in the analysis. The DKK1 samples are excluded.
TREATMENT_COLUMNS = dict(
    zip(
        [f"2KDNXB_{n}_count" for n in (1, 2, 3, 7, 8, 9)],
        ["E11_XAV", "B10_XAV", "C3_XAV", "E11_DMSO", "B10_DMSO", "C3_DMSO"],
    )
)


def labels(ids):
    """Reuse saved row labels, or repeat the first-hit human MyGene query."""
    cache = INPUT / "gene_labels.csv"
    if cache.exists():
        names = pd.read_csv(cache, keep_default_na=False).set_index("ensembl").symbol
        if names.index.has_duplicates or not ids.isin(names.index).all():
            raise ValueError("Need one cached label for each filtered Ensembl ID.")
        result = names.loc[ids]
    else:
        from mygene import MyGeneInfo

        hits = MyGeneInfo().querymany(
            ids.tolist(), scopes="ensembl.gene", fields="symbol", species="human", best_match=True
        )
        annotations = pd.DataFrame(hits).drop_duplicates("query", keep="first")
        names = annotations.set_index("query").symbol.reindex(ids)
        # Preserve the original label convention for duplicate and missing symbols.
        duplicated = names.duplicated(keep=False)
        result = pd.Series(
            [
                f"{s} {gene}" if dup else (gene if pd.isna(s) else s)
                for gene, s, dup in zip(ids, names, duplicated)
            ],
            index=ids,
            name="symbol",
        )
    if result.duplicated().any() or result.eq("").any():
        raise ValueError("Row labels must be unique and non-empty.")
    result.to_csv(DATA / "gene_labels.csv", index_label="ensembl")
    return result


def main():
    DATA.mkdir(exist_ok=True)
    first = pd.read_csv(INPUT / "day10_capacitation_previous.csv", index_col="Geneid")
    first.index = first.index.str.split(".").str[0]
    second = pd.read_csv(INPUT / "2KDNXB-expression-matrix.tsv", sep="\t", index_col="gene_id")
    second = second[list(TREATMENT_COLUMNS)].rename(columns=TREATMENT_COLUMNS)
    first, second = first[UNTREATED], second[TREATED]
    for frame in (first, second):
        if frame.index.has_duplicates or frame.isna().any().any() or (frame < 0).any().any():
            raise ValueError("Check Ensembl identifiers and count columns in each input.")
    merged = pd.concat([first, second], axis=1, sort=False)
    merged.to_csv(DATA / "Exp_merged.csv")
    filtered = merged.loc[(merged >= 5).sum(axis=1) >= 2].copy()
    filtered.to_csv(DATA / "Exp_merged_filtered.csv")
    filtered.index = labels(filtered.index)
    # Retain the unfilled matrix for the later missing-annotation audit.
    filtered = filtered.fillna(0)
    filtered.to_csv(DATA / "Exp_merged_filtered_symboled.csv")
    stringent = filtered.loc[(filtered >= 10).sum(axis=1) >= 5]
    stringent.to_csv(DATA / "Exp_merged_filtered_symboled_stringent.csv")
    print(f"{len(filtered)} genes passed the first filter, {len(stringent)} passed both.")


if __name__ == "__main__":
    main()
