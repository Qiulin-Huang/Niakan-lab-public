"""Reproduce both Figure S6B panels from the original promoter overlap counts."""

import os
from pathlib import Path

import forestplot as fp
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint

BASE = Path(__file__).resolve().parent
shared = os.environ.get("SALL2_INPUT_ROOT")
INPUT = Path(shared) / "Promoter binding" if shared else BASE / "inputs"
OUTPUT = BASE / "results"


def panel(frame, column, label):
    data = frame[["TF", "total", column]].rename(columns={column: "overlaps"}).copy()
    if not data["overlaps"].between(0, data["total"]).all():
        raise ValueError("Promoter overlaps must be between zero and the total peak count.")
    data["percent"] = 100 * data.overlaps / data.total
    intervals = [
        proportion_confint(k, n, alpha=0.05, method="wilson")
        for k, n in zip(data.overlaps, data.total)
    ]
    data["lower_95"], data["upper_95"] = zip(*[(100 * lo, 100 * hi) for lo, hi in intervals])

    # Pool counts across the five comparators before calculating their
    # proportion, so each peak carries equal weight.
    sall2 = data.TF.eq("SALL2")
    k, n = data.loc[sall2, ["overlaps", "total"]].iloc[0].astype(int)
    ko, no = data.loc[~sall2, ["overlaps", "total"]].sum().astype(int)
    table = [[k, n - k], [ko, no - ko]]
    odds, p = fisher_exact(table, alternative="greater")
    data = data.sort_values("percent", ascending=False)
    data.to_csv(OUTPUT / (column + "_proportions.tsv"), index=False, sep="\t")

    data["p_value"] = ""
    data.loc[data.TF.eq("SALL2"), "p_value"] = f"{p:.2e}"
    ax = fp.forestplot(
        data,
        estimate="percent",
        ll="lower_95",
        hl="upper_95",
        varlabel="TF",
        xlabel=label + " promoter binding proportion (%)",
        rightannote=["p_value"],
        right_annoteheaders=["Fisher p"],
        figsize=(6, 4.5),
    )
    ax.figure.savefig(OUTPUT / (column + ".pdf"), bbox_inches="tight")
    plt.close(ax.figure)
    print(f"{label}    {k}/{n} vs {ko}/{no}    Fisher p = {p:.2e}")
    return dict(
        promoter=column,
        SALL2_overlaps=k,
        SALL2_peaks=n,
        pooled_overlaps=ko,
        pooled_peaks=no,
        odds_ratio=odds,
        p_greater=p,
    )


def main():
    OUTPUT.mkdir(exist_ok=True)
    frame = pd.read_csv(INPUT / "peak_counts.csv")
    factors = {"SALL2", "KLF4", "NANOG", "OCT4", "SOX2", "pSTAT3"}
    if set(frame.TF) != factors or not frame.TF.is_unique:
        raise ValueError("Supply one row for each factor in Figure S6B.")
    counts = frame[["total", "lncRNA", "protein_coding"]]
    if (
        counts.isna().any().any()
        or not counts.eq(counts.round()).all().all()
        or (frame.total <= 0).any()
    ):
        raise ValueError("Use whole peak counts with positive totals.")
    tests = [panel(frame, "lncRNA", "lncRNA"), panel(frame, "protein_coding", "Protein coding")]
    pd.DataFrame(tests).to_csv(OUTPUT / "fisher_tests.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
