# Promoter binding in Figure S6B

Run `python promoter_binding.py` in an environment with pandas, SciPy, statsmodels, Matplotlib and forestplot. To recreate the tested environment, use Python 3.8 and run `python -m pip install -r requirements.txt` in an isolated environment.

The script combines the two final plotting cells from the original analysis. Supply `inputs/peak_counts.csv` with columns `TF,total,lncRNA,protein_coding` and one row each for SALL2, KLF4, NANOG, OCT4, SOX2 and pSTAT3. The three numeric columns give the total peaks and the numbers assigned to each promoter class. With `SALL2_INPUT_ROOT` set, place the file under `Promoter binding/` in that directory. Both panels use the same denominators. The starting point is the annotated peak counts. Upstream peak processing is in the [CUT&Tag workflow](../sh%20script%20workflow/).

Each square denotes the percentage of all peaks for a factor assigned to that promoter class. Bars are 95% Wilson score intervals. For each class the one-sided Fisher test compares SALL2 to all five other factors pooled, with columns for overlapping and remaining peaks. The alternative is a greater proportion for SALL2. These intervals describe individual peak sets and do not measure variation between experiments.

The comparator profiles include NANOG, OCT4, SOX2 and pSTAT3 from [GSE291713](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291713) and KLF4 from [GSE167988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167988). The profiles span different culture conditions.

The script writes two PDFs, the underlying proportions and intervals, and `fisher_tests.tsv` under `results/`. The final figure layout was assembled separately.
