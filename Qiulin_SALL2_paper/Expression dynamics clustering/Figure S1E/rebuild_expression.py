#!/usr/bin/env python3
"""Rebuild the nine-stage mean expression profiles for Figure S1E.

Use linear source assays over a common set of genes. Preserve the original
663 cell identities and stage annotations. The early embryo assay contains
linear abundance values and may reflect FPKM units.
"""

from __future__ import annotations

import hashlib
import os
import json
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

# Keep portable HDF5 string encodings even when pandas 3 infers StringDtype.
pd.options.future.infer_string = False

BASE = Path(__file__).resolve().parent
shared = os.environ.get("SALL2_INPUT_ROOT")
ROOT = Path(shared) / "Figure S1E" if shared else BASE / "inputs"
HERE = BASE / "results"
TARGET = 10000.0
STAGES = {
    "Morula": "Morula",
    "Epiblast (pre-implantation)": "Pre-implantation Epiblast",
    "Epiblast (9 dpf in vitro)": "9 dpf Epiblast",
    "Epiblast (10 dpf in vitro)": "10 dpf Epiblast",
    "Epiblast (12 dpf in vitro)": "12 dpf Epiblast",
    "Epiblast (14 dpf in vitro)": "14 dpf Epiblast",
    "Epiblast (Gastrulation)": "Gastrulation Epiblast",
    "Primitive streak (Gastrulation)": "Primitive Streak",
    "Nascent mesoderm (Gastrulation)": "Nascent Mesoderm",
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_obs_column(f, key):
    g = f["obs"]
    node = g[key]
    if "__categories" in g and key in g["__categories"]:
        categories = g["__categories"][key].asstr()[:]
        return np.array([categories[i] if i >= 0 else "" for i in node[:]])
    return node.asstr()[:] if node.dtype.kind in "OSU" else node[:]


def source(path, assay):
    with h5py.File(path, "r") as f:
        root = f["assays/" + assay]
        g = root["counts"]
        x = (
            sparse.csc_matrix(
                (g["data"][:], g["indices"][:], g["indptr"][:]), shape=g.attrs["dims"]
            )
            .T.tocsr()
            .astype(np.float64)
        )
        genes = root["features"].asstr()[:].astype(str)
        cells = f["cell.names"].asstr()[:].astype(str)
    if len(set(genes)) != len(genes) or len(set(cells)) != len(cells):
        raise ValueError(f"Duplicate feature or cell identifiers in {path}")
    if not np.isfinite(x.data).all() or (x.data < 0).any():
        raise ValueError(f"Invalid linear values in {path}")
    return dict(X=x, genes=genes, cells=cells, file=path, assay=assay)


def match_cell(combined_id, available):
    """Remove only recorded numeric AnnData concatenation suffixes."""
    candidates = []
    name = combined_id
    for _ in range(5):
        if name in available:
            candidates.append(name)
        stripped = re.sub(r"-\d+$", "", name)
        if stripped == name:
            break
        name = stripped
    if len(candidates) != 1:
        raise ValueError(f"Cell {combined_id} matches {candidates}")
    return candidates[0]


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    sources = {
        "Blasto_Morula": source(ROOT / "blasto_morula_sce.h5Seurat", "originalexp"),
        "Xiang": source(ROOT / "Xiang_raw_annotated.h5Seurat", "RNA"),
        "Tyser": source(ROOT / "Data/Tyser/Normalized_Annotated_Tyser.h5Seurat", "RNA"),
    }
    original_tfs = (
        pd.read_csv(ROOT / "df_mean_expression_TFs_mbtx.tsv", sep="\t", usecols=[0])
        .iloc[:, 0]
        .tolist()
    )
    if len(set(original_tfs)) != len(original_tfs) or any(pd.isna(g) for g in original_tfs):
        raise ValueError("Supply one unique TF identifier per row.")
    # Restrict punctuation rescue to established TF symbols in the original TF
    # list and an unambiguous existing source feature. No fuzzy name matching.
    tyser = sources["Tyser"]
    tyser_original = set(tyser["genes"])
    aliases = []
    reverse_alias = {}
    for gene in original_tfs:
        dotted = gene.replace("-", ".")
        if gene not in tyser_original and "-" in gene and dotted in tyser_original:
            if dotted in reverse_alias:
                raise ValueError(f"Ambiguous punctuation mapping: {gene}")
            reverse_alias[dotted] = gene
            aliases.append(
                dict(
                    source="Tyser",
                    original_feature=dotted,
                    canonical_symbol=gene,
                    rule="unique hyphen/dot TF punctuation variant",
                )
            )
    tyser["genes"] = np.array([reverse_alias.get(g, g) for g in tyser["genes"]])
    if len(set(tyser["genes"])) != len(tyser["genes"]):
        raise ValueError("Gene aliases introduced duplicated columns")
    common = set.intersection(*(set(s["genes"]) for s in sources.values()))
    genes = np.array(sorted(common))
    if not len(genes):
        raise ValueError("No common measured features")
    with h5py.File(ROOT / "adata_rawcount_mbtx_lognormed.h5ad", "r") as f:
        # Only metadata is read from the defective result, never expression X.
        cell_ids = read_obs_column(f, f["obs"].attrs["_index"]).astype(str)
        dataset = read_obs_column(f, "Dataset").astype(str)
        stage = read_obs_column(f, "cell_type_batch").astype(str)
    if len(cell_ids) != 663 or set(stage) != set(STAGES):
        raise ValueError("Unexpected legacy cell population or stages")
    dataset_sources = {
        "Pet": "Blasto_Morula",
        "Blk": "Blasto_Morula",
        "Yan": "Blasto_Morula",
        "Xia": "Xiang",
        "Tys": "Tyser",
    }
    if set(dataset) != set(dataset_sources):
        raise ValueError("Unexpected study labels")
    selected = {}
    for label, s in sources.items():
        gene_lookup = {g: i for i, g in enumerate(s["genes"])}
        s["common_X"] = s["X"][:, [gene_lookup[g] for g in genes]].tocsr()
        s["cell_lookup"] = {c: i for i, c in enumerate(s["cells"])}
        selected[label] = []
    rows, obs_records = [], []
    for cell, study, stage_name in zip(cell_ids, dataset, stage):
        label = dataset_sources[study]
        s = sources[label]
        source_id = match_cell(cell, s["cell_lookup"])
        selected[label].append(source_id)
        rows.append(s["common_X"].getrow(s["cell_lookup"][source_id]))
        obs_records.append(
            dict(
                cell_id=cell,
                Dataset=study,
                cell_type_batch=stage_name,
                source_block=label,
                source_cell_id=source_id,
                Cell_stage=STAGES[stage_name],
            )
        )
    if any(len(v) != len(set(v)) for v in selected.values()):
        raise ValueError("A source cell was duplicated during alignment")
    linear = sparse.vstack(rows, format="csr")
    totals = np.asarray(linear.sum(axis=1)).ravel()
    if not np.all(totals > 0):
        raise ValueError("Zero-library cells must not be normalized silently")
    norm = linear.multiply((TARGET / totals)[:, None]).tocsr()
    logged = norm.copy()
    np.log1p(logged.data, out=logged.data)
    if not np.allclose(np.asarray(norm.sum(axis=1)).ravel(), TARGET, atol=1e-8, rtol=0):
        raise ValueError("Normalization totals failed validation")
    if not np.allclose(np.expm1(logged.data), norm.data, atol=1e-10, rtol=1e-12):
        raise ValueError("One-log inversion check failed")
    obs = pd.DataFrame(obs_records).set_index("cell_id")
    obs["linear_total_common_genes"] = totals
    obs["normalization_multiplier"] = TARGET / totals
    obs["cell_type_batch"] = pd.Categorical(
        obs["cell_type_batch"], categories=list(STAGES), ordered=True
    )
    var = pd.DataFrame(index=pd.Index(genes, name="GENE.ID"))
    var["in_original_tf_list"] = var.index.isin(original_tfs)
    adata = ad.AnnData(X=logged, obs=obs, var=var)
    adata.layers["linear_expression"] = linear
    adata.layers["normalized_expression"] = norm
    adata.uns["log1p"] = {"base": None}
    adata.uns["normalization"] = dict(
        target_sum=TARGET,
        denominator="common measured genes",
        log_applications=1,
        logarithm="natural log1p",
    )
    adata.uns["input_sources"] = {
        k: str(v["file"].relative_to(ROOT)) + ":assays/" + v["assay"] + "/counts"
        for k, v in sources.items()
    }
    adata.uns["limitations"] = (
        "Legacy early-embryo input is fractional linear abundance described as FPKM. "
        "Scaling does not remove gene-length, assay, batch, or study/stage-confounding effects. "
        "These are descriptive cross-study dynamics, not batch-corrected differential-expression results."
    )
    h5ad_path = HERE / "adata_mbtx_corrected_lognormed.h5ad"
    adata.write_h5ad(h5ad_path, compression="gzip")
    means = np.column_stack([np.asarray(logged[stage == s].mean(axis=0)).ravel() for s in STAGES])
    full_table = pd.DataFrame(
        means, index=pd.Index(genes, name="GENE.ID"), columns=list(STAGES.values())
    )
    keep = [g for g in original_tfs if g in common]
    tf_table = full_table.loc[keep]
    full_table.to_csv(
        HERE / "Mean_expression_in_cell_type_mbtx_corrected.tsv", sep="\t", float_format="%.17g"
    )
    tf_path = HERE / "df_mean_expression_TFs_mbtx_corrected.tsv"
    tf_table.to_csv(tf_path, sep="\t", float_format="%.17g")
    obs.to_csv(HERE / "cell_provenance.tsv", sep="\t")
    pd.DataFrame(aliases).to_csv(HERE / "gene_symbol_mappings.tsv", sep="\t", index=False)
    source_gene_sets = {k: set(s["genes"]) for k, s in sources.items()}
    availability = pd.DataFrame(
        {k: [g in gene_set for g in original_tfs] for k, gene_set in source_gene_sets.items()},
        index=pd.Index(original_tfs, name="GENE.ID"),
    )
    availability["retained_for_clustering"] = availability.all(axis=1)
    availability["reason"] = [
        "retained"
        if g in common
        else "Absent from source feature list: "
        + ", ".join(k for k in sources if not availability.loc[g, k])
        for g in original_tfs
    ]
    availability.to_csv(HERE / "TF_source_coverage.tsv", sep="\t")
    availability[~availability["retained_for_clustering"]].to_csv(
        HERE / "TFs_excluded_missing_source_features.tsv", sep="\t"
    )
    # Reopen the written AnnData and tabular artifacts, not just in-memory data.
    reopened = ad.read_h5ad(h5ad_path)
    written = pd.read_csv(tf_path, sep="\t", index_col=0)
    assert np.array_equal(reopened.obs_names, cell_ids)
    assert np.array_equal(reopened.var_names, genes)
    assert (reopened.X != logged).nnz == 0
    assert (reopened.layers["linear_expression"] != linear).nnz == 0
    assert np.allclose(written.values, tf_table.values, atol=1e-14, rtol=1e-14)
    report = dict(
        status="passed",
        cells=len(cell_ids),
        stages=len(STAGES),
        common_measured_genes=len(genes),
        original_tf_count=len(original_tfs),
        retained_tf_count=len(keep),
        excluded_tf_count=len(original_tfs) - len(keep),
        target_sum=TARGET,
        log_applications=1,
        cell_counts_by_stage={STAGES[s]: int(np.sum(stage == s)) for s in STAGES},
        source_cells_selected={k: len(v) for k, v in selected.items()},
        source_gene_counts={k: len(v["genes"]) for k, v in sources.items()},
        source_sha256={
            str(v["file"].relative_to(ROOT)): sha256(v["file"]) for v in sources.values()
        },
        normalization_max_total_error=float(
            np.max(abs(np.asarray(norm.sum(axis=1)).ravel() - TARGET))
        ),
        log_inverse_max_error=float(np.max(abs(np.expm1(logged.data) - norm.data))),
        corrected_tf_value_range=[float(tf_table.values.min()), float(tf_table.values.max())],
        all_source_files_preserved=True,
        identifiers="exact cell IDs with explicit concatenation suffix removal; exact common gene symbols plus listed unique Tyser TF punctuation variants",
        limitations=adata.uns["limitations"],
        versions={
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "anndata": ad.__version__,
            "h5py": h5py.__version__,
        },
    )
    (HERE / "normalization_validation.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
