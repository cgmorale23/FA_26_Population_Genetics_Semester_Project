# ADMIXTURE from 22 sample-level joint-BAM hard calls

This directory contains the primary ADMIXTURE results for 22 elephants (14 public and eight Zambian). The two branches were analyzed separately: AdapterRemoval paired plus collapsed reads, and fastp_merge paired plus merged reads. Earlier paired-only exploratory results have been superseded for the main analysis.

## Input provenance and preparation

- Sample-level BAM creation: `scripts/joint_bam_admixture/joint_bam.sbatch` (`samtools merge`, followed by BAM indexing). Its input lists were supplied by the 22-sample imputation workflow.
- Full-depth joint-BAM hard-call BCF run: `/N/scratch/xta1/ZambiaElephants/qc/roh/joint_bam_hardcall/20261203_090748`. The BCF production scripts are `scripts/joint_bam_roh/submit_joint_bam_roh.sh` and `scripts/joint_bam_roh/joint_bam_roh_call_array.sbatch`. The latter uses BCFtools 1.17 on one joint BAM per sample, with `--ignore-RG`, minimum MAPQ 30 and BQ 25, FORMAT/DP and FORMAT/AD annotations, and the multiallelic caller with GQ output.
- ADMIXTURE input preparation: `scripts/joint_bam_admixture_branch_specific/branch_specific_only.sbatch`, run `/N/scratch/xta1/ZambiaElephants/qc/popgen/joint_bam_admixture_branch_specific/20261204_095831`. Per branch, concatenate chromosomes 1–27, retain biallelic SNPs, use BCFtools 1.17 to calculate MAF and missingness, retain MAF ≥ 0.05 and missingness ≤ 0.10, set unique `CHROM:POS:REF:ALT` IDs, convert to PLINK 1.9, and prune LD with `--indep-pairwise 50 5 0.2`. The SNP panels are branch-specific; they are not an intersection shared across both branches.
- After filtering: AdapterRemoval 21,264,603 SNPs; 946,945 after LD pruning. fastp_merge 20,950,248 SNPs; 917,894 after LD pruning. Each branch has 22 individuals.
- ADMIXTURE 1.4.0 unsupervised analyses: K = 1 in job 13424252; K = 2–6 in job 13424394. Each branch/K has 10 seeded runs with 10-fold CV (`--cv=10`, `-j2`). The lowest-CV replicate for each branch/K supplies the plotted Q values. K = 1 is included only in the CV plot.

## Files

- `cv_errors_by_replicate.tsv`: every CV score, including the job and array task.
- `cv_summary.tsv` and `best_replicates.tsv`: summary and selected runs for each branch and K.
- `Q/` and `input_fam/`: all 120 raw Q matrices and the exact sample order used to interpret each matrix.
- `ancestry_best_replicate_K2-K6.tsv`: all 22 Q vectors for each branch at K = 2–6, ordered to consistently display the K = 2 forest-associated component second. Component numbers beyond K = 2 are descriptive labels, not fixed biological populations. The plotting script records each permutation in `ORDER`.
- `cv_error_K1-K6.pdf/png` and `ancestry_K2` through `ancestry_K6.pdf/png`: report and presentation figures.

The CV bars span the observed minimum and maximum across 10 runs. K = 2 has the lowest mean CV error in both branches. At K = 3, the selected AdapterRemoval solution differs from the paired-only selected solution; alternate paired-only replicates already showed similar solutions. Interpret additional components cautiously.

## Reproduce small results

The source Q files and Slurm CV output remain on Quartz. To regenerate the tables and figures from a compact archive containing all 120 Q files, all 120 Slurm `.out` files, and branch-specific `.fam` files:

```bash
python3 scripts/admixture_22/build_joint_admixture_release.py \
  joint_bam_admixture_repo_bundle.tar.gz \
  results/admixture/joint_bam_hardcall_13424252_13424394
```

This uses Python 3 and Matplotlib. The original Slurm logs remain on Quartz; all replicate-level CV scores and Q matrices are tracked here.
