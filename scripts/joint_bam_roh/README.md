# Joint-BAM hard-call ROH workflow

This workflow calls autosomal hard genotypes from the already-created 22-sample joint BAMs, then runs PLINK ROH on the 14 public and 8 Zambia elephants together within each preprocessing branch. It covers the two available joint-read branches:

- `adapterremoval`: paired + collapsed reads
- `fastp_merge`: paired + merged reads

There is no `current_fastp` joint BAM because that processing branch has only paired reads in the current dataset. The workflow does not combine the two branches with each other.

## Stages

1. `submit_joint_bam_roh.sh` checks for exactly one indexed joint BAM per sample and branch, writes sample/BAM manifests, and submits the chromosome-call array.
2. `joint_bam_roh_call_array.sbatch` runs BCFtools mpileup/call for 27 autosomes × 2 branches, with mapping quality 30 and base quality 25. Each BAM is treated as one sample regardless of its embedded read-group labels; the output sample names are reset to the ordered sample list.
3. `joint_bam_roh_prepare.sbatch` concatenates autosomes, retains biallelic SNP records, changes chromosome labels to 1–27, strips non-autosomal contig declarations, and verifies 22 samples. It then submits the sensitivity array and summary job.
4. `joint_bam_roh_sensitivity_array.sbatch` performs a one-factor-at-a-time ROH sensitivity analysis, holding the other PLINK settings at the shared baseline (1 Mb minimum length, 100 SNP minimum, 3 window heterozygotes, 20 window missing calls). It also varies each factor over levels used in the earlier Zambia parameter grid. Genotype calling and variant filtering stay fixed, so this isolates PLINK ROH settings.
5. `joint_bam_roh_aggregate.sbatch` writes per-individual and cohort-group summaries, with separate public and Zambia rows.

The 10 scenarios per branch are baseline plus min ROH length 500/1,500 kb, min SNP count 50/150, window heterozygotes 1/5, and window missing calls 5/10/40. Other PLINK settings are density 50 kb, maximum gap 1 Mb, 50 SNPs/window, and window threshold 0.05. Total: 20 sensitivity jobs across both branches.

This is a hard-call analysis, not an ANGSD/Beagle imputation replicate. It uses only autosomal biallelic SNPs observed by the joint calling workflow and does not apply a DP mask or MAF filter in the primary set. Interpret the sensitivity results with that callability/site-set limitation in mind. The group summary is the mean across the 14 public or 8 Zambia samples; per-sample values are also retained.

## Run on Quartz

Copy these scripts to:

`/N/scratch/xta1/ZambiaElephants/slurm/scripts/joint_bam_roh/`

Then run:

```bash
chmod +x /N/scratch/xta1/ZambiaElephants/slurm/scripts/joint_bam_roh/submit_joint_bam_roh.sh
bash /N/scratch/xta1/ZambiaElephants/slurm/scripts/joint_bam_roh/submit_joint_bam_roh.sh
```

Defaults point to the joint BAMs under `qc/roh/imputation_22/20261130_111433/joint_bams/` and the LoxAfr4 reference. Override `JOINT_BASE`, `REF`, or `RUN` in the environment if those paths differ.
