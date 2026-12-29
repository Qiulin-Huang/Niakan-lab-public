# WNT inhibition at day 10

These scripts cover Figures 4G–L and S6F. The two experiments are analyzed separately for inference. In the untreated experiment, the controls are F12, B2 and B11 and the mutants are B10, C3 and E11. In the treatment experiment, the same three mutant lines were measured with DMSO and XAV. The treatment design blocks on cell line.

## Inputs

Create `inputs/` here or use `WNT inhibition/` under the directory named by the environment variable `SALL2_INPUT_ROOT`. Supply the following files.

- `day10_capacitation_previous.csv` contains gene counts for untreated lines. The first column is `Geneid`, followed by the six line identifiers above in any order. Versions are removed from Ensembl gene IDs.
- `2KDNXB-expression-matrix.tsv` contains the provider's fractional counts indexed by `gene_id`. For the XAV samples, `2KDNXB_1_count`, `2KDNXB_2_count` and `2KDNXB_3_count` correspond to E11, B10 and C3. Samples 7, 8 and 9 are their DMSO counterparts in the same order.
- `gene_labels.csv` is optional. The columns are `ensembl` and `symbol`, with one unique display label per retained ID. For the exact historical labels, use the archived mapping. If it is absent the script queries MyGene.info for human gene IDs, retains the first hit and disambiguates repeated symbols with Ensembl IDs. Annotation changes can affect symbol-based analyses. The resulting mapping is saved in `data/`.

The scripts write intermediate matrices under `data/` and derived results under `tables/`, `qc/` and `figures/`. Use a fresh output directory for a different input set. Expression data and third-party gene sets are supplied separately.

## Run the count and expression analyses

The analysis used Python 3.8.10, R 4.1.3, DESeq2 1.34.0 and limma 3.50.3. Run the following commands from this directory in an isolated Python environment. For an offline run with a saved label mapping the mygene package is optional.

```sh
python -m pip install -r requirements.txt
python code/00_prepare_counts.py
Rscript --vanilla code/01_transform.R
Rscript --vanilla code/02_count_models.R
python code/03_expression_and_scores.py
python code/04_genome_wide.py
```

The merge retains genes with at least 5 counts in two samples, then requires at least 10 counts in five of the twelve samples. The original merged table preserves which gene IDs were missing from each experiment. Fractional counts are rounded before the count models.

| Panels | Analysis |
| --- | --- |
| 4H, 4L | The plotted points are batch-adjusted variance-stabilized expression. The annotations come from independent DESeq2 models for genotype and for treatment with a line effect. Genes absent from either experiment's original annotation are excluded from these models. |
| 4I | Principal component analysis of the adjusted matrix. The script also plots the unadjusted matrix for comparison. |
| 4J | The original descriptive analysis used the full filtered matrix with missing entries filled as zero. Within each experiment the script divides counts by median-ratio size factors, averages each group, adds 0.5 to each mean and takes the log2 ratio. The solid line is an ordinary least-squares fit. Color classes depend on the direction of change and the untreated twofold threshold. |
| 4K | For each gene, the adjusted expression across all twelve samples supplies the mean and sample SD. The same scales are applied to unadjusted expression for two-sided Welch and paired t-tests. Benjamini–Hochberg adjustment covers the six primary tests together. The secondary panels form a separate family. |
| 4G, S6F | Continue with the [pathway workflow](pathways/). Its untreated contrast is WT versus KO, the reverse of the genotype axis in 4J. |

The adjusted matrix aligns the two mutant reference groups by construction. It is used to display patterns across experiments. The untreated mutant samples are distinct from the DMSO-treated samples. The study has no treated control arm for estimating a genotype-by-treatment interaction.
