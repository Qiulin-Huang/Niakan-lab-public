# SALL2 isoforms in day-10 E8 cultures

Figure S3B–D compares the paired-end libraries for E11 (SALL2 mutant, [SRR37676545](https://www.ncbi.nlm.nih.gov/sra/SRR37676545)) and B11 (unedited control, [SRR37676589](https://www.ncbi.nlm.nih.gov/sra/SRR37676589)). Both belong to [PRJNA1439293](https://www.ebi.ac.uk/ena/browser/view/PRJNA1439293). There is one library per clone. This is a descriptive comparison.

## Run from the public archives

Start in this directory with an empty working area and a 64-bit Python 3.12 environment. Allow several tens of gigabytes for raw reads, extraction and indices. The analysis was run with 32 GB of RAM. The driver verifies inputs with Python assertions, so run without `-O`.

Install [SRA Toolkit 3.4.1](https://github.com/ncbi/sra-tools/releases/tag/3.4.1), [kallisto 0.51.1](https://github.com/pachterlab/kallisto/releases/tag/v0.51.1) and [Bowtie 2.5.5](https://github.com/BenLangmead/bowtie2/releases/tag/v2.5.5). Place `vdb-validate`, `fasterq-dump`, `vdb-dump`, `kallisto`, `bowtie2-build-s` and `bowtie2-align-s` on PATH.

```sh
python -m pip install -r requirements.txt
python work/code/run_analysis.py
```

The driver retrieves the two ENA run records, the NCBI SRA files and the [GENCODE v50](https://www.gencodegenes.org/human/release_50.html) reference. It validates sample identities and file checksums. A local copy of each original SRA object may be placed in `work/data/<run>/<run>.sra` and verified reference files may be placed in `work/reference/` to avoid downloading them again.

- `--parallel` fits the two primary libraries concurrently and needs more memory.
- `--sensitivity` also estimates abundance while ignoring orientation. These fits are kept separate from the plotted estimates.
- `--figures-only` redraws the panels from a completed run. The plotting code uses Arial when available, with the ReportLab Vera fonts as a fallback. To use another Arial installation set `ARIAL_DIR` to the folder containing `arial.ttf`, `arialbd.ttf` and `ariali.ttf`.

## What the scripts calculate

**S3B · Abundance.** After checking strand orientation on complete fragments the workflow runs kallisto in reverse-stranded mode on the complete primary-assembly transcriptome with k = 31. Estimated TPM values for the seven annotated SALL2 transcripts can include reads shared by several models. Multithreaded runs can yield small differences in estimated effective lengths and the last decimal places of TPM.

**S3C · Splice junctions.** For each event the two mates are scanned for exact 41-base markers with at least 15 bases on each side and Phred quality of at least 20 throughout. A pair counts once per event. The code verifies marker specificity against the transcriptome and genome, checks an independent 30-base scan and confirms qualifying spots with `vdb-dump`. A junction shared by SALL2-205 and SALL2-206 cannot distinguish those models.

**S3D · Coverage.** Both mates must match a common SALL2 transcript exactly with no complete paired match to another gene. Concordant, end-to-end Bowtie 2 alignments are projected onto GRCh38. Mate overlap contributes once. Tied perfect placements are recorded and the first is plotted. This rule is stricter than the local marker test in S3C.

## Outputs

`Results/` contains the comparison PDF, SVG and 600 dpi PNG, plus `Source data/` with abundance estimates, fragment counts, matched read IDs, coverage, checks and bedGraph tracks. The tabular depths use 1-based positions. The bedGraph files use 0-based, half-open intervals. The plot follows SALL2 transcription from higher to lower coordinates on chromosome 14. Large generated files remain under `work/` and are ignored by Git.
