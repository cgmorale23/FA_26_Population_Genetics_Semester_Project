# Zambian Elephant Genomics

This project analyzes genomic inbreeding and population structure in 22 African elephants: eight focal Zambian elephants and 14 public comparison individuals. Analyses use the LoxAfr4 reference and its 27 autosomes.

## Current ADMIXTURE analysis

The primary ADMIXTURE inputs are hard-called genotypes from one sample-level joint BAM per elephant and preprocessing branch. AdapterRemoval combines paired and collapsed reads; fastp_merge combines paired and merged reads. BCFtools jointly called the 22 individuals within each branch. Branch-specific biallelic SNP datasets were filtered at MAF >= 0.05 and missingness <= 0.10, then LD-pruned with PLINK `--indep-pairwise 50 5 0.2`.

ADMIXTURE 1.4.0 was run without population labels at K = 1–6, with 10 seeded replicates and 10-fold cross-validation per branch and K. Scripts and the run-specific figures, Q matrices, and CV scores are under `scripts/joint_bam_admixture*`, `scripts/admixture_22/`, and `results/admixture/joint_bam_hardcall_13424252_13424394/`.

## ROH analyses

The repository contains full-cohort joint-BAM hard-call ROH results, genotype-likelihood-informed analyses converted to posterior genotypes for PLINK, and sensitivity analyses of preprocessing, read type, depth, filtering, and ROH parameters. Each result directory documents its own input and scope. Historical exploratory runs should not be presented as the primary full-cohort analysis.

## Other data and provenance

Table 1 and ROH input diagnostics are under `results/qc/table1_and_roh_diagnostics/`. The retained `scripts/pca_plink_22/` workflow uses paired-only BAMs; a PCA figure made with that workflow must be identified by that input source. Large BAM and BCF files remain on IU storage rather than in this repository.

Collaborators: Camille Morales and Xiaoyue Tang. Project PI: Matthew Hahn.
