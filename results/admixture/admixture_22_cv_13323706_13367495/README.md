# ADMIXTURE Cross-Validation Results (K = 1–6)

This directory contains the complete cross-validation results for the two preprocessing branches, including replicate-level scores, summary statistics, selected minimum-error replicates, and the CV error figure.

## Files

- `cv_errors_by_replicate.tsv`: all 120 observed CV errors (10 replicates for each of K = 1–6 in each branch), with Slurm job and array task identifiers.
- `admixture_cv_summary.tsv`: replicate count, mean CV error, and observed minimum and maximum for each branch and K.
- `best_cv_replicates.tsv`: lowest-error replicate for each branch and K.
- `admixture_cv_error_by_k.png`: high-resolution raster figure for presentations.
- `admixture_cv_error_by_k.pdf`: vector figure for reports.
- `admixture_cv_error_by_k.svg`: editable vector figure.
- `plot_cv_error.py`: standalone plotting script for regenerating the figure from the summary TSV.

## Run provenance

The input genotype run is `20261127_220121_13255737`, under the project ADMIXTURE analysis on the IU Quartz cluster. The two preprocessing branches are `adapterremoval` and `fastp_merge`. Each branch has 22 individuals.

- K = 1 was run in Slurm job `13367495` (array tasks 0–19).
- K = 2–6 were run in Slurm job `13323706` (array tasks 0–99).
- Each branch/K combination has 10 independent replicates.
- In job `13323706`, tasks 0–49 correspond to `adapterremoval`, tasks 50–99 to `fastp_merge`; within each 50-task block, K values 2–6 each occupy 10 tasks in ascending order. Replicates are numbered 1–10 within each K block.
- In job `13367495`, tasks 0–9 correspond to `adapterremoval` and tasks 10–19 to `fastp_merge`; each block contains the 10 K = 1 replicates.

The replicate-level scores were transcribed from the ADMIXTURE CV error lines in the Slurm output files supplied for these jobs. The summary statistics were recalculated from those 120 values and rounded to five decimal places. Figure points are means; error bars show the observed minimum-to-maximum range across the 10 replicates, not confidence intervals.

## Interpretation

Among the tested values K = 1–6, K = 2 has the lowest mean CV error in both branches. CV error helps compare the tested models; it does not by itself establish biological population boundaries or the timing of admixture.

## Regenerate the figure

Install Python 3, NumPy, and Matplotlib, then run from this directory:

```bash
python3 plot_cv_error.py --summary admixture_cv_summary.tsv --out-prefix admixture_cv_error_by_k
```
