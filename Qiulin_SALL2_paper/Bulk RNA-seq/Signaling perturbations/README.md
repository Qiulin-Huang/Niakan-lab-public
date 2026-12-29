# Signaling perturbations at day 10

These scripts reproduce the analyses for Figures 6A–C and S7A and prepare the five input lists for Figure S7B. They start at the filtered, gene-labeled featureCounts matrix used by the original notebooks.

## Inputs

Place `gene_counts_basic_multimapping_trimmed_filtered_symboled.csv` in `inputs/` or in `Signaling perturbations/` under `SALL2_INPUT_ROOT`. The first column is `symbol` with unique gene labels. The remaining columns contain nonnegative integer counts named `clone_condition`, for example `B11_E8`. The source analysis retained rows with at least 30 counts in at least two libraries across the full experiment. Repeated gene symbols were disambiguated with Ensembl IDs.

- Controls are F12, B2 and B11. SALL2 mutants are B10, C3 and E11.
- Each clone contributes one library per condition. The eight conditions are `N2B27`, `E6`, `E6+TGFb`, `E6+FGF2`, `E6+TGFb+FGF2`, `E8`, `E8+A83` and `E8+Ulix`.

## Run

The verification used R 4.1.3 with DESeq2 1.34.0 and Python 3.8.10. From this directory run

```sh
python -m pip install -r requirements.txt
Rscript --vanilla 01_count_models.R
python 02_plot_signaling.py
python 03_enrichr_lists.py
```

The R script writes the transformed matrix, a contrast list, ten DESeq2 result tables and the R session information to `tables/`. The plotting script writes plot summaries there and vector PDFs in `figures/`. The journal panels were assembled separately.

## Volcano plots

The original DESeq2 analyses fit a separate one-factor model for each comparison, with three clones per group and no clone blocking. Wald tests use Benjamini–Hochberg adjustment within each contrast. Points are highlighted when the adjusted p value is below 0.05 and the absolute log2 fold change is at least one. Positive fold changes indicate greater expression in the first group.

| Panel | First group | Reference group |
| --- | --- | --- |
| 6A | E6 + TGFβ | E6 + TGFβ + FGF2, same genotype |
| 6B | E8 + A83-01 | E8, same genotype |
| S7A, left pair | Mutant in E6 + TGFβ + FGF2 or E8 | Control in the same medium |
| S7A, middle pair | E6 + FGF2 | E6 + TGFβ + FGF2, same genotype |
| S7A, right pair | Control or mutant in E6 | Control in E6 + TGFβ + FGF2 |

## Pathway analysis inputs for S7B

`03_enrichr_lists.py` writes five headerless, one-column files in `tables/enrichr/`. The original contrast numbers are 1 and 12 for FGF2 withdrawal in controls and mutants, 4 and 10 for A83-01 treatment in controls and mutants, and 8 for mutant versus control in E8.

The source notebook selected genes with positive log2 fold change and nominal Wald p < 0.05, excluding empty symbols and labels containing spaces. The volcano plots above use a different filter. The subsequent enrichment step used the KEGG 2021 Human library in Enrichr and the Enrichment Analysis Visualizer Appyter for the pathway UMAP. Adjusted pathway p values apply at that stage. The script stops at the local gene lists and makes no web requests.

## Expression profiles in 6C

The script applies DESeq2's variance-stabilizing transformation across all 48 libraries with a condition-by-genotype group factor and `blind = FALSE`. The plot shows five media, ordered as in the source plots. Each box contains three clones. At this sample size whiskers extend to the extremes. The trophoblast marker list uses `ERVW-1` from the expression matrix and the original plotting notebook.

For each genotype, the original plotting code averaged each medium's three expression values, applied LOWESS with a fraction of 0.1, then used Seaborn's linear regression on those five points. At this fraction the five means are unchanged. The horizontal axis encodes the display order of media. It has no physical units. Bands show 95% bootstrap confidence intervals around the fitted lines. The script fixes the bootstrap seeds for reproducible rendering. The original unseeded bands can differ slightly.
