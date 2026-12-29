"""Prepare original count matrices and audit input; no synthetic zeros or inherited filters."""

import csv
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT.parent / "WNT inhibition"
for folder in ["data", "tables", "qc"]:
    (ROOT / folder).mkdir(exist_ok=True, parents=True)
shared = os.environ.get("SALL2_INPUT_ROOT")
primed_input = Path(shared) / "Primed H9" if shared else ROOT / "inputs"
day10_input = Path(shared) / "WNT inhibition" if shared else WORK / "inputs"
primed_file = primed_input / "expression-matrix.tsv"
day10_file = day10_input / "day10_capacitation_previous.csv"
prior_file = WORK / "tables/count_model_ko.csv"
with primed_file.open(encoding="utf-8-sig") as f:
    original_header = next(csv.reader(f, delimiter="\t"))
p = pd.read_csv(primed_file, sep="\t")
assert p.gene_id.notna().all() and not p.gene_id.duplicated().any()
assert p.shape[1] == 15
# The deposited column order alternates CPM and count for each clone.
# Verify the adjacent CPM identifiers before resolving the duplicate header.
expected = [
    "Control_rep_1",
    "Control_rep_2",
    "Control_rep_3",
    "SALL2KO_rep_1",
    "SALL2KO_rep_2",
    "SALL2KO_rep_3",
]
provider_ids = [f"JLV5ST_{n}" for n in range(1, 7)]
provider_layout = original_header[3::2] == [x + "_cpm" for x in provider_ids]
count_ids = provider_ids if provider_layout else expected
if original_header[3::2] != [x + "_cpm" for x in count_ids]:
    raise ValueError("Unexpected sample order or missing CPM columns.")
for i, header in enumerate(original_header[4::2]):
    if header != count_ids[i] + "_count" and not (
        not provider_layout and i == 2 and header == "Control_rep_2_count"
    ):
        raise ValueError("Unexpected sample count header " + header)
counts = p.iloc[:, [4, 6, 8, 10, 12, 14]].copy()
cpms = p.iloc[:, [3, 5, 7, 9, 11, 13]].copy()
names = expected
counts.columns = cpms.columns = names
counts.index = cpms.index = p.gene_id
ann = p[["gene_id", "gene_name", "gene_biotype"]].rename(columns={"gene_name": "gene_symbol"})
ann.gene_symbol = ann.gene_symbol.fillna(ann.gene_id)
assert np.isfinite(counts.values).all() and counts.ge(0).all().all()
pairing = []
for i, name in enumerate(names):
    c, m = counts[name].values, cpms[name].values
    assert np.array_equal(c == 0, m == 0)
    positive = c > 0
    ratio = c[positive] * 1e6 / m[positive]
    lib = np.median(ratio)
    max_cpm_error = np.max(np.abs(m - c / lib * 1e6))
    # CPM table serialization introduces sub-micro-CPM decimal differences.
    assert max_cpm_error < 1e-6
    pairing.append(
        dict(
            sample=name,
            original_cpm_header=original_header[3 + 2 * i],
            original_count_header=original_header[4 + 2 * i],
            derived_count_header=name,
            inferred_CPM_denominator=lib,
            summed_assigned_counts=c.sum(),
            CPM_denominator_to_assigned_sum=lib / c.sum(),
            max_absolute_CPM_reconstruction_error=max_cpm_error,
            nonzero_genes=positive.sum(),
            fractional_count_values=np.sum(c != np.round(c)),
        )
    )
pd.DataFrame(pairing).to_csv(ROOT / "qc/primed_column_pairing_audit.csv", index=False)
ann.to_csv(ROOT / "data/primed_gene_annotation.csv", index=False)
counts.to_csv(ROOT / "data/primed_raw_counts.csv", index_label="gene_id")

d = pd.read_csv(day10_file)
d["gene_id"] = d.Geneid.str.replace(r"\.[0-9]+$", "", regex=True)
assert not d.gene_id.duplicated().any()
dn = ["F12", "B2", "B11", "B10", "C3", "E11"]
dc = d.set_index("gene_id")[dn]
assert np.isfinite(dc.values).all() and dc.ge(0).all().all()
prior = pd.read_csv(prior_file)
prior_map = prior.set_index("ensembl").gene_symbol.to_dict()
primary_map = ann.set_index("gene_id").gene_symbol.to_dict()
biotype_map = ann.set_index("gene_id").gene_biotype.to_dict()
da = pd.DataFrame({"gene_id": dc.index})
da["gene_symbol"] = da.gene_id.map(primary_map).fillna(da.gene_id.map(prior_map)).fillna(da.gene_id)
da["gene_biotype"] = da.gene_id.map(biotype_map).fillna("not_in_primed_annotation")
da.to_csv(ROOT / "data/day10_gene_annotation.csv", index=False)
dc.to_csv(ROOT / "data/day10_raw_counts.csv", index_label="gene_id")
metadata = []
for study, samples in [("primed", names), ("day10", dn)]:
    for i, sample in enumerate(samples):
        metadata.append(
            dict(
                study=study,
                sample=sample,
                genotype="WT" if i < 3 else "KO",
                replicate=i % 3 + 1,
                background="H9" if study == "primed" else "Loke10",
                cell_state="conventional primed"
                if study == "primed"
                else "day10 capacitated/partially primed",
                editing_state="primed" if study == "primed" else "naive",
                replicate_unit="clonal replicate",
            )
        )
pd.DataFrame(metadata).to_csv(ROOT / "tables/sample_metadata.csv", index=False)

# The original Exp2 matrix is used independently of Exp3. Quantify agreement with
# the older annotation-filtered merged table without adopting that table's filter.
merged_file = WORK / "data/Exp_merged.csv"
merged = pd.read_csv(merged_file, index_col=0)
merged.index = merged.index.str.replace(r"\.[0-9]+$", "", regex=True)
common = dc.index.intersection(merged.index)
delta = dc.loc[common, dn].values - merged.loc[common, dn].values
finite = np.isfinite(delta)
audit = dict(
    primed_genes=len(counts),
    day10_genes=len(dc),
    common_gene_ids=len(counts.index.intersection(dc.index)),
    primed_missing_gene_symbols=int(p.gene_name.isna().sum()),
    primed_duplicate_gene_symbols=int(ann.gene_symbol.duplicated().sum()),
    day10_fractional_values=int((dc.values != np.round(dc.values)).sum()),
    day10_prior_merged_common_genes=len(common),
    day10_prior_merged_finite_values=int(finite.sum()),
    day10_prior_merged_max_absolute_count_difference=float(np.max(np.abs(delta[finite]))),
    third_control_header_repaired=(original_header[8] == "Control_rep_2_count"),
    source_sha256={
        f.name: hashlib.sha256(f.read_bytes()).hexdigest()
        for f in [primed_file, day10_file, prior_file, merged_file]
    },
)
(ROOT / "qc/input_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
print(json.dumps(audit, indent=2))
