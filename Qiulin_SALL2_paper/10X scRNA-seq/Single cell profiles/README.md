# Single-cell expression and differentiation trajectories

These scripts cover the expression analysis and source plots for Figures 4A–D, 5A–I, S5A–D and S6E. The original single-cell analysis contains one multiome sample per genotype. Tests compare individual cells within these data. Independent biological replication is limited to the sample level.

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
python plot_supplement.py
```

For Figure 4 alone, run `primed_wilcoxon.py` and `python plot_cells.py --figure 4`. To repeat the enrichment step on a completed ranking use `python trajectory_enrichment.py --enrichment-only`. The source figures, full numerical comparisons and selected results are written under `results/`. Cropping, composite layouts and editorial labels were applied separately.

For S5D, run `01_time_course.R` in the [priming time course](../../Bulk%20RNA-seq/Priming%20time%20course/) first. Then run `python supplement_enrichment.py` here. To supply the guided day-10 DESeq2 table from another location, use `--bulk PATH_TO_CSV`. To repeat enrichment using the two previously generated single-cell rankings, add `--enrichment-only`.

## Supplementary panels

**S5A–C.** The PCA plots show sample membership and the resolution 0.1 cell states. The resolution sweep uses Leiden clustering with seed zero on the saved neighbor graph. The silhouette calculation uses Euclidean distances over the saved PCA coordinates. The lowest resolution yields a single cluster. It is retained in the table and omitted from both curves because its silhouette score is undefined. Use `python plot_supplement.py --plots-only` to skip the sweep.

**S5D.** The three contrasts are day-10 guided mutants versus controls in bulk RNA-seq, all mutant versus all control cells, and differentiating cells (cluster 3 at resolution 0.1) versus all remaining cells. The last comparison pools genotypes. Both single-cell rankings use Scanpy Wilcoxon tests. Each enrichment ranks genes by descending log2 fold change after dropping missing values. GSEApy tests the full C2 collection separately for each contrast with seed 123, 1,000 permutations, weight 1 and 15–500 matched genes per set. The plots then display eight pathways in the same order. Results go to `results/S5D/`.

**S6E.** The three maps use the saved UMAP coordinates, normalized FZD4, FZD5 and FZD7 expression, and gene-specific limits from the plotting notebook. Use the sample and cluster reference maps from 4A and 4B with these panels.

## Main figures

**4A–C.** The plots use the saved UMAP and the three clusters at resolution 0.1. Dot area is scaled from the fraction of cells with positive expression. The color summarizes mean expression among positive cells, with limits of 0 and 2. The marker list is taken from the plotting notebook and includes DUSP16. The underlying fractions and means are available in `Figure_4C_dots.csv`.

**4D.** Following the original analysis, select labels 1 and 2 at resolution 0.4. The subset contains 10,402 WT and 8,399 SALL2KO cells. The two-sided Scanpy Wilcoxon rank-sum test compares SALL2KO with WT over all genes using the original default of no tie correction. The script reports Benjamini–Hochberg adjusted p values. UMAPs show the full population and violins show the selected subset.

**5A–E, G–I.** The plotting script uses precomputed pseudotime, diffusion components 2 and 4 in two dimensions and components 2, 3 and 4 in three dimensions. The PCA and marker plots retain the original display ranges before figure assembly. The resolution 0.7 partition is recomputed on the saved neighbor graph with seed zero. Integer cluster labels depend on graph construction, cell order and software versions.

**5F.** The comparison is restricted to the two branches. The lower branch is cluster 7 and the upper branch is cluster 8. The script checks the cluster sizes before computing the Wilcoxon rankings. It ranks genes by descending Scanpy log fold change for cluster 7 relative to 8, runs GSEApy on the full C2 collection with 1,000 permutations, seed 123 and matched set sizes of 15–500, then selects the PID HNF3A, HNF3B and BMP pathways for display. Tied log fold changes occur in the data. Reproducibility depends on preserving exported row order and matching the software environment.
