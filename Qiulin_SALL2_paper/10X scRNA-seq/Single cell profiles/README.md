# Single-cell expression and differentiation trajectories

These scripts cover the expression analysis and source plots for Figures 4A–D and 5A–I. The original analysis contains one multiome sample per genotype. Tests compare individual cells within these data. Independent biological replication is limited to the sample level.

## Inputs

Supply the following files in `inputs/` here, or in `Single cell profiles/` under the directory set by `SALL2_INPUT_ROOT`.

- `Concat_SALL2KO_WT_savepoint3.h5ad` from the [single-cell preprocessing notebook](../02_Preprocessing_WT_and_KO.ipynb). The checkpoint used here has 25,120 cells and 30,976 genes, with the normalized expression matrix in `X`. Its observations include `Sample`, `leiden_0.1`, `leiden_0.4` and `dpt_pseudotime`. The original graph and PCA, UMAP and diffusion coordinates must be retained.
- [MSigDB C2 release 2025.1.Hs](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/c2.all.v2025.1.Hs.symbols.gmt), saved as `c2.all.v2025.1.Hs.symbols.gmt`, for the preranked analysis.

## Run

The verification used Python 3.8.10 with the packages listed in `requirements.txt`. In a dedicated environment, run these commands from this directory.

```sh
python -m pip install -r requirements.txt
python primed_wilcoxon.py
python trajectory_enrichment.py
python plot_cells.py
```

For Figure 4 alone, run `primed_wilcoxon.py` and `python plot_cells.py --figure 4`. To repeat the enrichment step on a completed ranking use `python trajectory_enrichment.py --enrichment-only`. The source figures, full numerical comparisons and selected results are written under `results/`. Cropping, composite layouts and editorial labels were applied separately.

## Analysis details

**4A–C.** The plots use the saved UMAP and the three clusters at resolution 0.1. Dot area is scaled from the fraction of cells with positive expression. The color summarizes mean expression among positive cells, with limits of 0 and 2. The marker list is taken from the plotting notebook and includes DUSP16. The underlying fractions and means are available in `Figure_4C_dots.csv`.

**4D.** Following the original analysis, select labels 1 and 2 at resolution 0.4. The subset contains 10,402 WT and 8,399 SALL2KO cells. The two-sided Scanpy Wilcoxon rank-sum test compares SALL2KO with WT over all genes using the original default of no tie correction. The script reports Benjamini–Hochberg adjusted p values. UMAPs show the full population and violins show the selected subset.

**5A–E, G–I.** The plotting script uses precomputed pseudotime, diffusion components 2 and 4 in two dimensions and components 2, 3 and 4 in three dimensions. The PCA and marker plots retain the original display ranges before figure assembly. The resolution 0.7 partition is recomputed on the saved neighbor graph with seed zero. Integer cluster labels depend on graph construction, cell order and software versions.

**5F.** The comparison is restricted to the two branches. The lower branch is cluster 7 and the upper branch is cluster 8. The script checks the cluster sizes before computing the Wilcoxon rankings. It ranks genes by descending Scanpy log fold change for cluster 7 relative to 8, runs GSEApy on the full C2 collection with 1,000 permutations, seed 123 and matched set sizes of 15–500, then selects the PID HNF3A, HNF3B and BMP pathways for display. Tied log fold changes occur in the data. Reproducibility depends on preserving exported row order and matching the software environment.
