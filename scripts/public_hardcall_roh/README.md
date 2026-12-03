# Public full-depth hard-call ROH workflow

This workflow calls un-imputed hard-call SNP genotypes from the 14 public Pečnerová samples using the full-depth duplicate-removed BAMs, then runs PLINK 1.9 ROH separately for each available branch/read-type stratum.

The five strata are AdapterRemoval paired/collapsed, current_fastp paired, and fastp_merge paired/merged. It does not combine read types, downsample, impute, or apply a MAF filter. Variant calling follows the Zambia pipeline: MQ 30, BQ 25, bcftools multiallelic calling, biallelic SNP output, FORMAT/DP and FORMAT/AD.

The PLINK pass uses autosomes 1-27 and the baseline settings: minimum ROH 1000 kb, 100 SNPs, density 50 kb, gap 1000 kb, 50-SNP windows, threshold 0.05, maximum 3 heterozygotes and 20 missing calls per window.

## Install on Quartz

Place these three files in `/N/scratch/xta1/ZambiaElephants/slurm/scripts/`:

- `public_hardcall_call_array.sbatch`
- `public_hardcall_finalize.sbatch`
- `submit_public_hardcall_roh.sh`

Then submit from Quartz:

```bash
bash /N/scratch/xta1/ZambiaElephants/slurm/scripts/submit_public_hardcall_roh.sh
```

The submitter verifies the 70 expected BAM/index inputs and reference, submits 135 chromosome-call tasks (5 strata x 27 autosomes, concurrency 6), then submits the merge and PLINK job with an `afterok` dependency. Results are written to `qc/roh/public_hardcall_full_depth/<run_id>/`.

## Main outputs

- `calls/<stratum>/...`: per-chromosome BCFs and merged autosomal BCFs.
- `roh/<stratum>/roh.hom`: segment-level PLINK ROH calls.
- `roh/<stratum>/roh.hom.indiv`: per-individual PLINK ROH summary.
- `public_hardcall_roh_by_sample.tsv`: per-sample segment count, total ROH kb, and FROH.
- `public_hardcall_roh_summary.tsv`: per-stratum cohort summaries.

This is a hard-call comparison workflow. It does not reproduce the paper's imputation/phasing workflow.
