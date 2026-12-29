# Guided and spontaneous priming

These scripts reproduce the guided time-course analyses in Figures 3A–F, S4A and S4G and the expression profiles in Figure 4F. They use the joint matrix of guided (G, E8) and spontaneous (S, N2B27) libraries. The spontaneous cultures switched to E8 after day 10.

## Inputs

From this directory put the following files in `inputs/` or in `Priming time course/` under `SALL2_INPUT_ROOT`.

- `Exp_merged_filtered_symboled_stringent.csv` is the gene-labeled integer count matrix with one unique symbol or disambiguated gene label per row. Use the first column for gene labels. Name the 48 sample columns `clone time (arm)`, for example `B2 day 10 (G)`. The original stringent filter required at least 50 counts in five or more libraries. The scripts check the filter and sample names.
- `c8.all.v2024.1.Hs.symbols.gmt` is the [MSigDB C8 cell type collection](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c8.all.v2024.1.Hs.symbols.gmt) for the first half of 3F.
- `epi_TE_PrE_gene_sets.gmt` contains the three curated human blastocyst marker sets for the second half of 3F. The term names are `EPI_HUMAN_BLASTOCYST`, `TE_HUMAN_BLASTOCYST` and `PRE_HUMAN_BLASTOCYST`. Supply a standard GMT file with one term, description and tab-separated gene symbols per line.
- `c5.all.v2024.1.Hs.symbols.gmt` is the MSigDB C5 ontology collection used for S4G. The enrichment steps require only their respective gene set files.

Controls are B2, B11 and F12. SALL2 mutants are C3, B10 and E11. Time labels are `naive`, `day 5`, `day 10` and `p5`.

## Commands

The rerun used R 4.1.3, DESeq2 1.34.0, limma 3.50.3 and Python 3.8.10. Install the Python dependencies in an isolated environment.

```sh
python -m pip install -r requirements.txt
Rscript --vanilla 01_time_course.R
python 02_time_course_plots.py
python replot_3E.py
python 03_enrichment.py
python 04_supplement.py
```

The scripts save numerical outputs to `tables/` and analysis plots to `figures/`. Labels and panel layout in the composite figures were prepared separately.

## How the panels are calculated

**3A.** The expression model uses group labels formed from genotype, time and priming arm. Naïve samples of the same genotype share one group across arms. The DESeq2 variance-stabilizing transformation uses `blind = FALSE`. For plotting, limma removes the batch effect while retaining the group design. The first batch contains guided naïve, day-5 and day-10 libraries. Guided P5 and all spontaneous libraries belong to the second batch. PCA is fitted to all 48 libraries and the 24 guided samples are shown.

**3B–D.** Each time and arm has its own DESeq2 model on raw counts, with three clones per genotype. Each Wald contrast is mutant versus control, with Benjamini–Hochberg adjustment across genes. The first count plot groups genes by the sign of the log2 fold change. The second requires an adjusted p value below 0.05 and an absolute log2 fold change of at least one. The day-10 volcano plots use those same thresholds. The TE labels mark significantly upregulated genes from the specified panel. The PrE labels identify the selected PrE genes.

**3E.** The heatmaps use the 24 guided samples from the integrated expression matrix. The script explicitly orders the genes and clones, then derives the labels from the same rows and columns as the plotted values. Each gene is standardized across those 24 samples using the population standard deviation. Each block has its own color scale. The script exports a PDF, a PNG and the labeled Z-scores under `figures/`. To reuse a previously integrated matrix, run `python replot_3E.py --matrix path/to/matrix.csv`.

**3F.** Genes are ranked by descending day-10 guided log2 fold change after excluding undefined values. GSEApy runs each collection separately with 1,000 permutations, seed 123, weight 1 and gene set sizes of 15–500 after matching. The cell-type plot shows five selected signatures from the complete C8 test. The blastocyst plot shows all three curated signatures. Tied ranks can be ordered differently across software builds.

**4F.** Boxplots show integrated variance-stabilized expression with three clones per group. The script exports the original plot components and a separate `Figure_4F_tests.csv` with raw and adjusted p values from the corresponding eight DESeq2 fits. It draws the individual points and boxes without overlaying significance symbols.

**S4A.** The script plots the four guided contrasts on a common scale. Orange marks genes with adjusted p < 0.05 and absolute log2 fold change ≥ 1. The table records the number of points beyond the display limits. Run `python 04_supplement.py --volcanoes-only` for S4A alone.

**S4G.** The day-10 guided ranking uses the same settings as 3F but tests the full C5 collection. The script selects positive normalized enrichment scores with FDR q < 0.25, then plots the ten highest scores in each of the biological process, molecular function and cellular component categories. It exports the complete C5 report and the three selected tables.
