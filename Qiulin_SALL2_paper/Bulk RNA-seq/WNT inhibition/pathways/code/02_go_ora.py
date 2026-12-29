"""Directional GO BP over-representation for the two SALL2/WNT contrasts.

Run after 01_prepare_inputs.py has written oriented_gene_statistics.csv.
Statistical tests use existing raw-count DESeq2 results, never VSD values.
The eligible background is the per-contrast finite-padj symbol representatives
with any GO BP annotation; independent-filtered genes cannot enter this DEG
background. A one-sided hypergeometric test is applied to every term with
15--500 background genes, including terms with no DEG overlaps. BH correction
is within each contrast and direction; a joint four-family BH sensitivity is
also supplied. An additional |log2FC| >= 1 sensitivity never replaces primary
q < 0.05 directional results.
"""

import hashlib
import json
import os
import platform
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import fisher_exact, hypergeom

ROOT = Path(__file__).resolve().parents[1]
shared = os.environ.get("SALL2_INPUT_ROOT")
LIBRARIES = (Path(shared) / "WNT inhibition" if shared else ROOT) / "libraries"
TABLES = ROOT / "tables"
LIBRARY = LIBRARIES / "c5.go.bp.v2026.1.Hs.symbols.gmt"
METADATA = LIBRARIES / "c5.go.bp.v2026.1.Hs.json"
STATS = TABLES / "oriented_gene_statistics.csv"
WNT_PATTERN = re.compile(r"WNT|BETA_CATENIN|TCF_LEF|TCF_DEPENDENT", re.I)
MIN_SIZE = 15
MAX_SIZE = 500
ALPHA = 0.05


def bh_adjust(p):
    """Benjamini--Hochberg, retaining the declared complete testing family."""
    p = np.asarray(p, dtype=float)
    assert np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all()
    if not len(p):
        return np.array([], dtype=float)
    order = np.argsort(p, kind="stable")
    adjusted = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    answer = np.empty_like(adjusted)
    answer[order] = np.minimum(adjusted, 1.0)
    return answer


def pathway_category(name):
    if "NONCANONICAL" in name or "NON_CANONICAL" in name or "PLANAR_CELL_POLARITY" in name:
        return "Noncanonical WNT / polarity"
    if "NEGATIVE_REGULATION" in name:
        return "Negative regulation of WNT"
    if "POSITIVE_REGULATION" in name:
        return "Positive regulation of WNT"
    if "REGULATION" in name:
        return "Regulation of WNT"
    if "BETA_CATENIN" in name or "CANONICAL_WNT" in name or "TCF" in name:
        return "Canonical WNT / beta-catenin"
    return "WNT-related process"


def read_pathways():
    pathways = {}
    with LIBRARY.open(encoding="utf-8") as handle:
        for line in handle:
            name, url, *genes = line.rstrip("\n").split("\t")
            assert name not in pathways
            pathways[name] = {"genes": set(genes), "gmt_url": url}
    metadata = json.loads(METADATA.read_text(encoding="utf-8"))
    for name, pathway in pathways.items():
        assert name in metadata
        assert pathway["genes"] == set(metadata[name]["geneSymbols"])
        pathway["go_id"] = metadata[name]["exactSource"]
        pathway["source_url"] = metadata[name]["externalDetailsURL"]
        pathway["msigdb_url"] = metadata[name]["msigdbURL"]
    return pathways


def analyze_frame(frame, pathways, threshold_name, abs_lfc_min):
    rows, summaries, membership, eligibilities = [], [], [], []
    annotated = set().union(*(v["genes"] for v in pathways.values()))
    for contrast, part in frame.groupby("contrast", sort=True):
        assert not part.gene_symbol.duplicated().any()
        eligible = part.loc[np.isfinite(part.padj) & np.isfinite(part.log2FoldChange)].copy()
        universe = set(eligible.gene_symbol) & annotated
        eligible = eligible[eligible.gene_symbol.isin(universe)].copy()
        term_background = {name: data["genes"] & universe for name, data in pathways.items()}
        tested = {
            name: genes
            for name, genes in term_background.items()
            if MIN_SIZE <= len(genes) <= MAX_SIZE
        }
        assert len(universe) > MAX_SIZE and tested
        if threshold_name == "primary":
            for _, gene in eligible.sort_values("gene_symbol").iterrows():
                membership.append(
                    {
                        "contrast": contrast,
                        "gene_symbol": gene.gene_symbol,
                        "symbol": gene.symbol,
                        "ensembl": gene.ensembl,
                        "log2FoldChange": gene.log2FoldChange,
                        "padj": gene.padj,
                        "DE_down": gene.padj < ALPHA and gene.log2FoldChange < 0,
                        "DE_up": gene.padj < ALPHA and gene.log2FoldChange > 0,
                    }
                )
            for name in sorted(pathways):
                if WNT_PATTERN.search(name):
                    size = len(term_background[name])
                    eligibilities.append(
                        {
                            "contrast": contrast,
                            "pathway": name,
                            "go_id": pathways[name]["go_id"],
                            "full_library_size": len(pathways[name]["genes"]),
                            "background_size": size,
                            "eligible_for_ORA": name in tested,
                            "exclusion_reason": ""
                            if name in tested
                            else (
                                "below 15 background genes"
                                if size < MIN_SIZE
                                else "above 500 background genes"
                            ),
                            "wnt_category": pathway_category(name),
                        }
                    )
        for direction, sign in (("down", -1), ("up", 1)):
            selected = eligible[
                (eligible.padj < ALPHA)
                & (sign * eligible.log2FoldChange > 0)
                & (eligible.log2FoldChange.abs() >= abs_lfc_min)
            ]
            query = set(selected.gene_symbol)
            assert query <= universe
            n, N = len(query), len(universe)
            family_rows = []
            for name in sorted(tested):
                term = tested[name]
                hits = sorted(query & term)
                k, K = len(hits), len(term)
                a, b, c, d = k, n - k, K - k, N - K - n + k
                assert min(a, b, c, d) >= 0
                pval = float(hypergeom.sf(k - 1, N, K, n)) if n else 1.0
                # Independent implementation check for a sample of each family.
                if len(family_rows) < 3 or WNT_PATTERN.search(name):
                    fp = float(fisher_exact([[a, b], [c, d]], alternative="greater")[1])
                    assert np.isclose(pval, fp, rtol=1e-9, atol=1e-14), (name, pval, fp)
                odds_ratio = a * d / (b * c) if b * c else (np.inf if a * d else np.nan)
                family_rows.append(
                    {
                        "contrast": contrast,
                        "direction": direction,
                        "threshold": threshold_name,
                        "pathway": name,
                        "term_display": name.removeprefix("GOBP_").replace("_", " ").lower()
                        if hasattr(name, "removeprefix")
                        else name[5:].replace("_", " ").lower(),
                        "go_id": pathways[name]["go_id"],
                        "source_url": pathways[name]["source_url"],
                        "msigdb_url": pathways[name]["msigdb_url"],
                        "universe_size": N,
                        "query_size": n,
                        "term_background_size": K,
                        "overlap_count": k,
                        "expected_overlap": n * K / N,
                        "gene_ratio": k / n if n else np.nan,
                        "background_ratio": K / N,
                        "fold_enrichment": (k / n) / (K / N) if n else np.nan,
                        "odds_ratio": odds_ratio,
                        "pvalue": pval,
                        "overlap_genes": ";".join(hits),
                        "wnt_related": bool(WNT_PATTERN.search(name)),
                        "wnt_category": pathway_category(name) if WNT_PATTERN.search(name) else "",
                    }
                )
            family = pd.DataFrame(family_rows)
            family["fdr_bh"] = bh_adjust(family.pvalue)
            family["family_tests"] = len(family)
            rows.append(family)
            summaries.append(
                {
                    "contrast": contrast,
                    "direction": direction,
                    "threshold": threshold_name,
                    "finite_padj_representatives": len(part[np.isfinite(part.padj)]),
                    "universe_size": N,
                    "query_size": n,
                    "eligible_terms": len(tested),
                    "zero_overlap_terms_included": int((family.overlap_count == 0).sum()),
                    "significant_terms_FDR_0_05": int((family.fdr_bh < ALPHA).sum()),
                    "significant_WNT_terms_FDR_0_05": int(
                        ((family.fdr_bh < ALPHA) & family.wnt_related).sum()
                    ),
                }
            )
    result = pd.concat(rows, ignore_index=True)
    result["fdr_bh_joint_four_families"] = bh_adjust(result.pvalue)
    result["joint_family_tests"] = len(result)
    result = result.sort_values(
        ["contrast", "direction", "fdr_bh", "pvalue", "pathway"], kind="stable"
    )
    return result, pd.DataFrame(summaries), pd.DataFrame(membership), pd.DataFrame(eligibilities)


def main():
    TABLES.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(STATS)
    required = {
        "gene_symbol",
        "symbol",
        "ensembl",
        "contrast",
        "log2FoldChange",
        "pvalue",
        "padj",
        "baseMean",
    }
    assert required <= set(frame.columns), sorted(frame.columns)
    assert set(frame.contrast) == {"WT_UT_vs_KO_UT", "KO_XAV_vs_KO_DMSO"}
    for col in ("pvalue", "padj", "log2FoldChange", "baseMean"):
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    assert frame.loc[frame.padj.notna(), "pvalue"].notna().all()
    pathways = read_pathways()
    primary, summary, membership, eligibility = analyze_frame(frame, pathways, "primary", 0)
    sensitivity, sensitivity_summary, _, _ = analyze_frame(frame, pathways, "abs_log2FC_ge_1", 1)
    primary.to_csv(TABLES / "go_ora_all.csv", index=False)
    primary[primary.wnt_related].to_csv(TABLES / "go_ora_wnt.csv", index=False)
    sensitivity.to_csv(TABLES / "go_ora_sensitivity_abs_lfc_1.csv", index=False)
    sensitivity[sensitivity.wnt_related].to_csv(
        TABLES / "go_ora_sensitivity_wnt_abs_lfc_1.csv", index=False
    )
    pd.concat([summary, sensitivity_summary]).to_csv(
        TABLES / "go_ora_analysis_summary.csv", index=False
    )
    membership.to_csv(TABLES / "go_ora_universe_genes.csv", index=False)
    membership[membership.DE_down | membership.DE_up].to_csv(
        TABLES / "go_ora_de_genes.csv", index=False
    )
    eligibility.to_csv(TABLES / "go_ora_wnt_term_eligibility.csv", index=False)
    methods = {
        "analysis": "Directional one-sided GO BP over-representation",
        "gene_set_library": "MSigDB c5.go.bp.v2026.1.Hs.symbols.gmt",
        "go_release": "GO-basic 2025-10-10; NCBI gene2go downloaded 2025-12-14, per MSigDB release notes",
        "ranking_input": "Existing oriented raw-count DESeq2 results; VSD not used for tests",
        "gene_mapping": "Uses the shared expression-based one-row-per-symbol representatives supplied upstream",
        "universe": "Per contrast, unique representative genes with finite DESeq2 padj and log2FC and at least one GO BP annotation, including annotations in terms outside size limits",
        "query": "DESeq2 padj < 0.05, separately log2FC < 0 (down) or > 0 (up)",
        "sensitivity": "Same query additionally requires absolute log2FC >= 1; separate testing families",
        "tested_terms": "All GO BP terms with 15 to 500 genes in the contrast-specific universe, including zero-overlap terms",
        "test": "P[X >= observed overlap] for X hypergeometric(N=universe, K=term background, n=query); same as one-sided Fisher exact test",
        "multiple_testing": "BH within each full contrast x direction family, plus BH across all four families as sensitivity. WNT subset is extracted after these corrections and never re-corrected in isolation.",
        "wnt_term_selection": WNT_PATTERN.pattern,
        "interpretation": "Enrichment of a GO term among downregulated genes supports lower expression of genes annotated to that process. It is not a signed pathway-activity estimate, especially for terms describing negative regulation and for mixed positive/negative regulators.",
        "limitation": "ORA is threshold dependent, GO terms overlap, and RNA-seq detection/length bias may affect results. Preranked GSEA is the primary threshold-free pathway analysis.",
        "sources": [
            "https://geneontology.org/docs/go-enrichment-analysis/",
            "https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2026.1.Hs/",
            "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/",
            "https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html",
        ],
        "input_sha256": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (STATS, LIBRARY, METADATA)
        },
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "qa": "Duplicate representative symbols disallowed; complete GO GMT/JSON membership equivalence verified; hypergeometric/Fisher exact agreement checked for all WNT terms and first three terms of each family; all contingency cells nonnegative.",
    }
    (TABLES / "go_ora_methods.json").write_text(json.dumps(methods, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print("\nPrimary WNT ORA terms with BH < 0.05:")
    print(
        primary.loc[
            primary.wnt_related & (primary.fdr_bh < 0.05),
            [
                "contrast",
                "direction",
                "pathway",
                "overlap_count",
                "query_size",
                "term_background_size",
                "fold_enrichment",
                "fdr_bh",
            ],
        ].to_string(index=False)
    )
    print("GO ORA tables and methods saved to", TABLES)


if __name__ == "__main__":
    main()
