# Single-nucleus chromatin accessibility in Figure 5

This workflow renders the LSI projections (5K and 5M), tests motifs in mutant nuclei (5O and 5Q) and plots four chromVAR score maps (5P and 5R). It follows the [upstream chromVAR analysis](../ATAC_ChromVAR_analysis.Rmd). The [violin plots for 5L and 5N](../Figure%205LN/) have their own input table.

## Run from the prepared inputs

Place these files in `inputs/` or the `Motif comparisons/` directory under `SALL2_INPUT_ROOT`.

- `Figure_5KM_LSI.tsv.gz` contains `sample`, `barcode`, `cluster`, `LSI_2` and `LSI_3` for B10 (mutant) and B11 (control). Barcodes are unique within each sample.
- `Figure_5OQ_chromvar.rds` is an R list. `scores` is the B10 chromVAR deviation matrix with versioned motif IDs on rows and barcodes on columns. `motif_names` is a named vector of TF labels keyed by motif ID.

The analysis was checked with R 4.1.3, scales 1.4.0, farver 2.1.1 and Python 3.8.10. Run from this directory.

```sh
python -m pip install -r requirements.txt
Rscript --vanilla 01_motif_tests.R
python 02_plot_motifs.py
Rscript --vanilla 03_plot_lsi.R
```

The scripts write two marker tables, an R session record and three vector PDFs under `results/`. To render the plots directly from the original named exports, place `cluster4_motifs_5clusters_named.csv` and `cluster1_motifs_5clusters_named.csv` in the input directory and run `python 02_plot_motifs.py --archived`. The required fields are motif ID in the first column (`Motif_ID` or unnamed), `avg_log2FC`, `p_val_adj` and `tf_name`. This option writes a separate PDF.

## Group identities and tests

| Panel | Sample | Comparison |
| --- | --- | --- |
| 5O | B10 | BMP-responsive cluster 4 versus all other B10 nuclei |
| 5Q | B10 | FGF-responsive cluster 1 versus all other B10 nuclei |

The mutant groups follow the five-cluster partition in 5K. The 5L violin plot used a different partition. Cluster numbers are sample-specific. These are within-sample comparisons of nuclei from a single library per genotype.

The R code reproduces the original Seurat marker statistics with two-sided Wilcoxon rank-sum tests, a continuity correction and Bonferroni adjustment over all motifs in the assay. For each group, the original data-slot calculation was `log2((sum(expm1(z)) + 1) / n)` for chromVAR scores `z`. The statistic `avg_log2FC` is the difference between the two transformed means. It is specific to this calculation and does not measure an RNA expression fold change. The positive-marker filter retains finite effects of at least 0.1 with at least 1% positive scores in either group.

Orange points have adjusted p < 0.05 and absolute `avg_log2FC` ≥ 1. Blue points are the other tested motifs. In 5Q, numeric zeros in the adjusted p column map to 304 on the vertical axis for display only. The statistical tables retain zeros. For the maps in 5P and 5R the light grey to blue gradient spans each motif's own range of chromVAR z-scores.

## Optional reconstruction of the prepared inputs

This step is specific to the archived, single-page vector LSI plots. It requires Python with PyMuPDF (tested separately in Python 3.12) and R. Use an empty input directory. The two steps can run in different environments as long as they use this same working directory.

```sh
python read_lsi_points.py PATH_TO_VECTOR_PDFS
Rscript --vanilla 00_prepare_inputs.R PATH_TO_SEURAT_OBJECTS
```

The plotted assignments were recovered because the saved objects contain an earlier clustering. The Python script reads the point colors and the ordered legend keys 0 to 4 in `LSI_SALL2KO_5clusters.pdf` and `LSI_WT_5clusters.pdf`. The R script reads `atac_chromvar_SALL2KO.rds` and `atac_chromvar.rds`, checks the draw order against every cell's LSI coordinates and writes the two prepared inputs. Each axis must match a linear rescaling of the original coordinates within 0.006 PDF points, allowing for rounding. Raster images and assembled journal pages cannot supply those assignments.
