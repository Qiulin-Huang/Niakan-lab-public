# SALL2 analysis code

Use the figure number to find the relevant analysis. Each linked directory contains the input format, software requirements, commands and output descriptions for that workflow.

## Figure guide

| Figure | Workflow | Analysis | Input subdirectory |
| --- | --- | --- | --- |
| 3A–F, 4F, S4A, S4G | [Priming time course](Bulk%20RNA-seq/Priming%20time%20course/) | PCA, per-time-point differential expression, [3E heatmaps](Bulk%20RNA-seq/Priming%20time%20course/replot_3E.py), enrichment and expression profiles | `Priming time course` |
| 4A–D, 5A–I, S5A–D, S6E | [Single-cell RNA profiles](10X%20scRNA-seq/Single%20cell%20profiles/) | Cell states, marker expression, resolution checks, branch comparisons and pathway enrichment | `Single cell profiles` |
| 4G–L, S6F | [WNT inhibition](Bulk%20RNA-seq/WNT%20inhibition/) | Untreated and XAV-treated cultures, marker scores and [pathway analyses](Bulk%20RNA-seq/WNT%20inhibition/pathways/) | `WNT inhibition` |
| 5K, 5M, 5O–R | [Chromatin accessibility and motif tests](10X%20scATAC-seq/Motif%20comparisons/) | LSI projections, within-sample comparisons and chromVAR score maps | `Motif comparisons` |
| 5L, 5N | [Motif activity distributions](10X%20scATAC-seq/Figure%205LN/) | Violin plots and state-specific medians | `Figure 5LN` |
| 6A–C, S7A–B | [Signaling perturbations](Bulk%20RNA-seq/Signaling%20perturbations/) | Ten count-model contrasts, expression profiles and five input lists for the S7B web analysis | `Signaling perturbations` |
| S1E | [Transcription factor dynamics](Expression%20dynamics%20clustering/Figure%20S1E/) | Expression across developmental stages and k-means clustering | `Figure S1E` |
| S3B–D | [SALL2 isoforms](Bulk%20RNA-seq/SALL2%20isoforms/) | E11 versus B11 in day-10 E8 cultures, transcript abundance, junction counts and read depth | Public sequencing archives |
| S4F | [Primed H9 marker scores](Bulk%20RNA-seq/Primed%20H9/) | Comparison with day-10 cultures | `Primed H9` |
| S6B | [Promoter binding](CUT%26Tag/Promoter%20binding/) | Wilson intervals and one-sided Fisher tests for two promoter classes | `Promoter binding` |

## Running the workflows

1. Start in the directory listed for the panel. Follow its README to select an environment. The Python and R versions vary by analysis.
2. Supply the input files separately. With `SALL2_INPUT_ROOT` set, place each set of inputs in the corresponding subdirectory in the last column. Otherwise use the local `inputs/` directory described in each workflow. The [S3B–D driver](Bulk%20RNA-seq/SALL2%20isoforms/work/code/run_analysis.py) retrieves its public sequencing and reference files directly.
3. Run the commands in the order given. Keep generated tables and figures in the local output directories. The scripts produce source plots for assembly.

For 4F, the expression plots and per-time-point statistical results are exported separately. For 5L, use its supplied cluster assignments. The mutant partition for 5K, 5O and 5Q differs from the one used for 5L. For S4C–E, the original plots came from the sequencing provider. The S4F workflow covers the downstream marker comparison. S7B gene lists are generated locally and the enrichment and visualization steps are documented separately.

## Upstream analyses

- [Bulk RNA sequencing](Bulk%20RNA-seq/), [single-cell RNA sequencing](10X%20scRNA-seq/) and [single-cell ATAC sequencing](10X%20scATAC-seq/ATAC_ChromVAR_analysis.Rmd)
- [CUT&Tag processing and binding profiles](CUT%26Tag/)
- [Single-cell dataset integration](scRNA-seq%20Datasets%20Integration/), [expression dynamics](Expression%20dynamics%20clustering/) and [predictive influence scoring](Predictive%20Influence%20Scoring/)
- [Conda environment files](Conda_Environment_Configuration/)
