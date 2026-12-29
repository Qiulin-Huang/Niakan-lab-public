# Transcription factor expression dynamics in Figure S1E

This is the 1,209-factor, 50-cluster analysis for the final expression dynamics panel. Use this directory for S1E. The parent directory contains the earlier clustering analysis.

## Source files

Place the following files in `inputs/` or in `Figure S1E/` under `SALL2_INPUT_ROOT`. Keep the subdirectory for Tyser.

| Filename | Information used |
| --- | --- |
| `blasto_morula_sce.h5Seurat` | Linear abundance from `originalexp/counts` for the early embryo studies |
| `Xiang_raw_annotated.h5Seurat` | Linear expression from `RNA/counts` |
| `Data/Tyser/Normalized_Annotated_Tyser.h5Seurat` | Linear expression from `RNA/counts` |
| `adata_rawcount_mbtx_lognormed.h5ad` | Cell identifiers and the original `Dataset` and `cell_type_batch` annotations only |
| `df_mean_expression_TFs_mbtx.tsv` | First column of 1,562 candidate TF identifiers, in their original order |

The [integration workflow](../../scRNA-seq%20Datasets%20Integration/) provides context for the original stage assignments. This analysis retains those assignments and rebuilds expression from the three linear source assays.

## Run

Use Python 3.12 and base R. The original clustering used R 4.5.2. R 4.1.3 also recovered the same assignments in a verification run. From this directory run

```sh
python -m pip install -r requirements.txt
python rebuild_expression.py
Rscript --vanilla cluster_corrected_expression.R
python plot_expression_dynamics.py
```

**Normalization.** The script matches 663 annotated cells to their source records, resolves unambiguous Tyser TF punctuation differences, and intersects the three feature lists. Within each cell it scales linear abundance over the 18,810 shared genes to a total of 10,000 and applies natural log1p once. It averages the resulting values across all cells in each of nine stages, including zeros. Of the candidate TFs, 353 lack a complete feature record and are listed separately. The retained profiles are descriptive. Assays and studies differ across developmental stages, and the early embryo linear measurements may be FPKM values.

**Clustering.** The 1,209 profiles enter Hartigan–Wong k-means at their stage-mean scale, with 50 clusters, seed 20260917, 100 starts and a maximum of 1,000 iterations. Cluster labels are ordered by peak stage, expression-weighted mean stage index, mean expression and fitted cluster number. The stage indices encode display order. They do not measure elapsed time.

**Plots.** The script matches expression rows and assignments by gene ID. Each panel shows individual TF trajectories and their arithmetic mean, with a vertical axis starting at zero and scaled per cluster. The compact SVG and 50 individual vector plots are in `figures/`. Final layout and emphasis colors were applied separately. Normalized data, source coverage, cell mapping, assignments, cluster centers and numerical checks are in `results/` and are excluded from Git.
