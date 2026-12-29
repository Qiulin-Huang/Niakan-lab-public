"""Orient existing count models and collapse duplicate symbols without using effects."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "tables"
TAB.mkdir(parents=True, exist_ok=True)
(ROOT / "qc").mkdir(parents=True, exist_ok=True)
SRC = ROOT.parent / "tables"
ko = pd.read_csv(SRC / "count_model_ko.csv").set_index("symbol")
xa = pd.read_csv(SRC / "count_model_xav.csv").set_index("symbol")
assert ko.index.equals(xa.index)
mapping = ko[["ensembl", "gene_symbol", "included_count_models"]].copy()
mapping["pooled_normalized_abundance"] = (ko.baseMean + xa.baseMean) / 2
mapping["resolved_symbol"] = (
    mapping.gene_symbol.notna()
    & ~mapping.gene_symbol.str.match(r"^ENSG\d+$", na=False)
    & ~mapping.gene_symbol.str.contains(r"\s", regex=True, na=False)
)
mapping["display_symbol"] = mapping.index
eligible = mapping[mapping.included_count_models & mapping.resolved_symbol].sort_values(
    ["gene_symbol", "pooled_normalized_abundance", "ensembl"],
    ascending=[True, False, True],
    kind="mergesort",
)
chosen = eligible.drop_duplicates("gene_symbol", keep="first")
mapping["retained_symbol_representative"] = mapping.index.isin(chosen.index)
mapping.to_csv(TAB / "gene_symbol_mapping.csv", index_label="symbol")
rows = []
qc = []
for name, df, orientation in [("WT_UT_vs_KO_UT", ko, -1), ("KO_XAV_vs_KO_DMSO", xa, 1)]:
    d = df.loc[
        chosen.index,
        ["ensembl", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"],
    ].copy()
    d["log2FoldChange"] *= orientation
    d["stat"] *= orientation
    d["contrast"] = name
    d["included_GSEA"] = np.isfinite(d.stat) & np.isfinite(d.pvalue)
    d["included_DE_universe"] = np.isfinite(d.padj)
    rows.append(d.reset_index())
    rank = d[d.included_GSEA].sort_values(
        ["stat", "gene_symbol"], ascending=[False, True], kind="mergesort"
    )
    rank[["gene_symbol", "stat"]].to_csv(TAB / (name + ".rnk"), sep="\t", index=False, header=False)
    qc.append(
        {
            "contrast": name,
            "symbol_representatives": len(d),
            "ranked_genes": len(rank),
            "unique_rank_values": rank.stat.nunique(),
            "tied_rank_values_extra_genes": int(rank.stat.duplicated().sum()),
            "DE_finite_padj_genes": int(d.included_DE_universe.sum()),
            "DE_down_FDR05": int(((d.padj < 0.05) & (d.log2FoldChange < 0)).sum()),
            "DE_up_FDR05": int(((d.padj < 0.05) & (d.log2FoldChange > 0)).sum()),
        }
    )
pd.concat(rows, ignore_index=True).to_csv(TAB / "oriented_gene_statistics.csv", index=False)
pd.DataFrame(qc).to_csv(TAB / "ranking_qc.csv", index=False)
print(pd.DataFrame(qc).to_string(index=False))
checks = {
    f.name: hashlib.sha256(f.read_bytes()).hexdigest()
    for f in [SRC / "count_model_ko.csv", SRC / "count_model_xav.csv"]
}
(ROOT / "qc" / "source_count_model_sha256.json").write_text(json.dumps(checks, indent=2))
