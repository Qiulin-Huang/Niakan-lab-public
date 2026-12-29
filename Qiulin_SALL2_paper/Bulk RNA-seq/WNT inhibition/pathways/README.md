# Hallmark enrichment and Gene Ontology analysis

Run this step after the [WNT count models](../). The inputs are `count_model_ko.csv` and `count_model_xav.csv` under the parent folder's `tables/` directory. Both contrasts use signed DESeq2 Wald statistics. The untreated contrast is reversed so the first groups are WT untreated and KO XAV, respectively.

## Reference collections

Obtain the following files from MSigDB release 2026.1.Hs and place them under `libraries/` here, or under `WNT inhibition/libraries/` in `SALL2_INPUT_ROOT`. The scripts check that the GO symbols in the GMT and JSON agree.

- [h.all.v2026.1.Hs.symbols.gmt](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt)
- [c5.go.bp.v2026.1.Hs.symbols.gmt](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/c5.go.bp.v2026.1.Hs.symbols.gmt)
- [c5.go.bp.v2026.1.Hs.json](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/c5.go.bp.v2026.1.Hs.json)

## Run

Use a separate Python 3.12 environment for GSEApy 1.3.1. From this directory run

```sh
python -m pip install -r requirements.txt
python code/00_prepare_rankings.py
python code/01_hallmark.py
python code/02_go_ora.py
python code/03_plot_pathways.py
```

**Figure 4G** uses one representative per resolved gene symbol, selected by pooled normalized abundance. Preranking uses every eligible gene with a finite statistic. The script runs the full Hallmark collection with size limits of 15–500, weight 1, seed 20260907 and the multilevel method. It retains the effective rankings and hit positions. Tied statistics can be ordered differently across software builds.

**Figure S6F** uses the genes significantly downregulated in the first group of each contrast. The query requires an adjusted p value below 0.05 and a negative log2 fold change. For each contrast the background comprises representative genes with finite adjusted p values and fold changes and at least one GO biological process annotation. One-sided hypergeometric tests include terms with 15–500 background genes, including terms with zero overlap. Benjamini–Hochberg correction is applied within each complete contrast and direction before choosing terms for display.

The panel combines the ten terms with the smallest adjusted p values in each contrast. An empty position means a term failed the size criterion in that contrast. The script also exports additional directions and effect-size sensitivity tables. `tables/Figure_S6F_terms.csv` identifies the displayed terms. The figure files contain the analytical plots before final figure assembly.
