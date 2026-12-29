# Figure 5L and 5N · chromVAR motif activity

Run `Rscript reproduce_Figure_5LN.R` from this directory. It uses base R and grid. The [scATAC workflow](../ATAC_ChromVAR_analysis.Rmd) covers the upstream motif analysis.

Place `Figure_5LN_per_cell_scores.tsv.gz` in `inputs/` or in `Figure 5LN/` under `SALL2_INPUT_ROOT`. The table contains one row per nucleus and the following fields.

- `panel` is 5L or 5N. `genotype` is KO (B10) or WT (B11). `barcode` identifies a nucleus within the sample.
- `cluster` and `cell_state` give the original five-state assignments for the motif panels. In order of naïve-like, WNT-responsive, WNT-unresponsive, BMP-responsive and FGF-responsive, the cluster keys are 3, 2, 0, 4, 1 for B10 and 1, 2, 0, 4, 3 for B11. The script checks the table labels using the spellings in `states`.
- `MA0468.1`, `MA1651.1`, `MA1115.1`, `MA0632.2`, `MA1557.1` and `MA0047.3` hold chromVAR deviation z-scores for DUX4, ZFP42, POU5F1, TCFL5, SMAD5 and FOXA2.

With `--from-rds`, the script also checks each barcode and score against `atac_chromvar_SALL2KO.rds` and `atac_chromvar.rds` in the input folder. The saved objects have earlier cluster assignments, so both modes use the table's five-state labels. Panel 5K used a different partition.

The script writes a vector PDF and a table of group sizes, score ranges and medians to `results/`. Violin height represents per-nucleus scores. Fill is scaled from minimum to maximum across the five state medians separately for each motif and genotype. There is one multiome sample per genotype.
