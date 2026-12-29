# Marker scores in established primed H9 and day-10 cultures

These scripts reproduce **Figure S4F**. They compare marker-panel scores in two experiments, with three controls and three targeted clones per experiment. Scores are centered within each experiment because background, editing stage and experimental conditions differ.

## Inputs and commands

Run the [WNT analysis](../WNT%20inhibition/) through `02_count_models.R` first. Its day-10 counts, merged gene IDs and label mapping are reused here. Use the same R and Python environment as for the WNT count models.

Save the original JLV5ST provider expression matrix as `inputs/expression-matrix.tsv`, or under `Primed H9/` in `SALL2_INPUT_ROOT`. It starts with `gene_id`, `gene_name` and `gene_biotype`, then alternating CPM and count columns for JLV5ST samples 1–6. The first three are the controls and the last three are the SALL2-targeted clones. The script also accepts the corresponding sample-named export, checks each CPM/count pair and handles the repeated second-control header in the local export without changing the input.

```sh
python code/00_prepare_counts.py
Rscript --vanilla code/01_count_models.R
python code/02_marker_scores.py
python code/03_plot_scores.py
```

DESeq2 size factors are estimated separately in each study from genes with at least ten rounded counts in three or more samples. The factors are applied to all measured genes. For repeated symbols the highest mean normalized expression determines the representative. The same markers measured in both experiments are used for each panel. For each clone the score averages log2(normalized count + 1) over those markers and subtracts the mean score of that experiment's controls.

The script saves individual scores, marker membership and group labels to `tables/marker_panel_sample_scores.csv`. Points represent clones and bars show the mean and sample standard deviation.

The PCA, differential expression and enrichment plots in S4C–E came from the JLV5ST analysis exports. The DESeq2 normalization here applies to the marker-score calculation in S4F.
