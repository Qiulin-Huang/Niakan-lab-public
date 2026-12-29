"""GSEApy preranked GSEA of complete MSigDB collections. No DEG prefilter."""

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
shared = os.environ.get("SALL2_INPUT_ROOT")
LIBRARIES = (Path(shared) / "WNT inhibition" if shared else ROOT) / "libraries"
FILES = {"Hallmark": "h.all.v2026.1.Hs.symbols.gmt"}
CONTRASTS = ["WT_UT_vs_KO_UT", "KO_XAV_vs_KO_DMSO"]


def read_gmt(file):
    sets = {}
    links = {}
    for line in Path(file).read_text(encoding="utf-8").splitlines():
        term, url, *genes = line.split("\t")
        sets[term] = list(dict.fromkeys(genes))
        links[term] = url
    return sets, links


def is_wnt(term):
    return any(t in term for t in ["WNT", "BETA_CATENIN", "BETA-CATENIN"])


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cache_context(collection, contrast, perms, threads, method):
    return {
        "rank_sha256": sha(ROOT / "tables" / (contrast + ".rnk")),
        "gmt_sha256": sha(LIBRARIES / FILES[collection]),
        "script_sha256": sha(__file__),
        "gseapy": gp.__version__,
        "numpy": np.__version__,
        "python": platform.python_version(),
        "collection": collection,
        "contrast": contrast,
        "method": method,
        "n_simple_draws": perms,
        "threads": threads,
        "seed": 20260907,
        "weight": 1,
        "min_size": 15,
        "max_size": 500,
        "sample_size": 101,
        "eps": 1e-10,
        "ascending": None,
    }


def cache_valid(collection, contrast, perms, threads, method):
    meta = ROOT / "qc" / f"gsea_cache_{method}_{collection}_{contrast}.json"
    if not meta.exists():
        return False
    saved = json.loads(meta.read_text())
    if saved["inputs"] != cache_context(collection, contrast, perms, threads, method):
        return False
    return all(
        (ROOT / p).exists() and sha(ROOT / p) == digest for p, digest in saved["outputs"].items()
    )


def run(collection, contrast, perms, threads, method):
    target = ROOT / "tables" / f"gsea_{method}_{collection}_{contrast}.csv"
    if cache_valid(collection, contrast, perms, threads, method):
        print("Using cached", target.name, flush=True)
        return
    rank = pd.read_csv(ROOT / "tables" / (contrast + ".rnk"), sep="\t", names=["gene", "stat"])
    sets, links = read_gmt(LIBRARIES / FILES[collection])
    universe = set(rank.gene)
    coverage = pd.DataFrame(
        [
            {
                "term": t,
                "set_size_original": len(g),
                "set_size_ranked": len(set(g) & universe),
                "eligible": 15 <= len(set(g) & universe) <= 500,
                "wnt_related": is_wnt(t),
            }
            for t, g in sets.items()
        ]
    )
    coverage.to_csv(ROOT / "tables" / f"gsea_coverage_{collection}_{contrast}.csv", index=False)
    print(
        "START",
        collection,
        contrast,
        "rank genes",
        len(rank),
        "sets",
        int(coverage.eligible.sum()),
        "permutations",
        perms,
        flush=True,
    )
    before = time.time()
    assert gp.__version__ == "1.3.1", "Use the environment with GSEApy 1.3.1"
    obj = gp.prerank(
        rnk=rank,
        gene_sets=sets,
        outdir=None,
        min_size=15,
        max_size=500,
        permutation_num=perms,
        weight=1,
        ascending=None,
        threads=threads,
        seed=20260907,
        no_plot=True,
        verbose=False,
        method=method,
        sample_size=101,
        eps=1e-10,
    )
    # ascending=None preserves the explicit statistic-descending, symbol-lexical
    # ordering. No artificial jitter is added to the tied gene-level statistics.
    obj.ranking.to_csv(
        ROOT / "tables" / f"gsea_effective_rank_{method}_{collection}_{contrast}.rnk",
        sep="\t",
        header=False,
    )
    rows = []
    selected = {}
    for term, res in obj.results.items():
        row = {k: v for k, v in res.items() if k not in ["RES", "hits"]}
        row.update(
            term=term,
            collection=collection,
            contrast=contrast,
            n_simple_draws=perms,
            method=method,
            set_size_original=len(sets[term]),
            set_size_ranked=len(set(sets[term]) & universe),
            source_url=links[term],
            wnt_related=is_wnt(term),
        )
        rows.append(row)
        if is_wnt(term):
            selected[term] = {
                "RES": list(np.asarray(res["RES"], dtype=float)),
                "hits": list(np.asarray(res["hits"], dtype=int).astype(int)),
                "es": float(res["es"]),
                "nes": float(res["nes"]),
                "pval": float(res["pval"]),
                "fdr": float(res["fdr"]),
                "lead_genes": res["lead_genes"],
            }
    out = pd.DataFrame(rows)
    # Multilevel primary: BH on multilevel p-values, within collection/contrast.
    # Library-provided fdr is retained separately, not relabeled as pooled-null
    # GSEA FDR from the different classic permutation implementation.
    out["q_BH"] = np.nan
    good = np.isfinite(out.pval)
    out.loc[good, "q_BH"] = multipletests(out.loc[good, "pval"], method="fdr_bh")[1]
    out["nominal_zero_exceedances"] = out.pval.eq(0)
    out["NES_direction"] = np.where(out.nes < 0, "lower in first group", "higher in first group")
    out.sort_values(["q_BH", "pval", "term"]).to_csv(target, index=False)

    # JSON excludes all non-WNT traces to keep artifacts manageable.
    def serial(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(str(type(x)))

    (ROOT / "tables" / f"gsea_WNT_traces_{method}_{collection}_{contrast}.json").write_text(
        json.dumps(selected, default=serial)
    )
    outputs = [
        target,
        ROOT / "tables" / f"gsea_WNT_traces_{method}_{collection}_{contrast}.json",
        ROOT / "tables" / f"gsea_effective_rank_{method}_{collection}_{contrast}.rnk",
        ROOT / "tables" / f"gsea_coverage_{collection}_{contrast}.csv",
    ]
    (ROOT / "qc" / f"gsea_cache_{method}_{collection}_{contrast}.json").write_text(
        json.dumps(
            {
                "inputs": cache_context(collection, contrast, perms, threads, method),
                "outputs": {p.relative_to(ROOT).as_posix(): sha(p) for p in outputs},
            },
            indent=2,
        )
    )
    print("DONE", collection, contrast, "seconds", round(time.time() - before, 1), flush=True)
    print(
        out[out.wnt_related][["term", "es", "nes", "pval", "q_BH", "set_size_ranked"]].to_string(
            index=False
        ),
        flush=True,
    )


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--collections", nargs="+", default=list(FILES))
    a.add_argument("--contrasts", nargs="+", default=CONTRASTS)
    a.add_argument("--permutations", type=int, default=1000)
    a.add_argument("--threads", type=int, default=4)
    a.add_argument("--method", choices=["multilevel", "permutation"], default="multilevel")
    args = a.parse_args()
    for collection in args.collections:
        for contrast in args.contrasts:
            run(collection, contrast, args.permutations, args.threads, args.method)
    if not all(
        cache_valid(c, k, args.permutations, args.threads, args.method)
        for c in FILES
        for k in CONTRASTS
    ):
        print("Partial run: combined table was not updated.", flush=True)
        return
    tables = []
    for collection in FILES:
        for contrast in CONTRASTS:
            path = ROOT / "tables" / f"gsea_{args.method}_{collection}_{contrast}.csv"
            if path.exists():
                tables.append(pd.read_csv(path))
    full = pd.concat(tables, ignore_index=True)
    full["q_BH_both_contrasts"] = np.nan
    for collection in full.collection.unique():
        mask = (full.collection == collection) & np.isfinite(full.pval)
        full.loc[mask, "q_BH_both_contrasts"] = multipletests(
            full.loc[mask, "pval"], method="fdr_bh"
        )[1]
    suffix = "" if args.method == "multilevel" else "_" + args.method
    full.to_csv(ROOT / "tables" / ("gsea_Hallmark_both" + suffix + ".csv"), index=False)
    full[full.wnt_related].to_csv(
        ROOT / "tables" / ("gsea_all_WNT_terms" + suffix + ".csv"), index=False
    )
    (ROOT / "qc" / "gsea_software.json").write_text(
        json.dumps(
            {
                "gseapy": gp.__version__,
                "python": sys.version,
                "numpy": np.__version__,
                "pandas": pd.__version__,
                "n_simple_draws": args.permutations,
                "seed": 20260907,
                "weight": 1,
                "min_size": 15,
                "max_size": 500,
                "method": args.method,
                "sample_size": 101,
                "eps": 1e-10,
                "null": "random gene-set membership; not phenotype permutation",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
