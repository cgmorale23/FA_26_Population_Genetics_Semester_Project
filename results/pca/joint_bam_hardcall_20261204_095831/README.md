# PCA from 22 sample-level joint-BAM hard calls

These PCA results come from the full-depth joint-BAM hard-call BCF run
`qc/roh/joint_bam_hardcall/20261203_090748`, followed by branch-specific
preparation run
`qc/popgen/joint_bam_admixture_branch_specific/20261204_095831`.

AdapterRemoval combines paired and collapsed reads; fastp_merge combines
paired and merged reads. For each branch, the preparation workflow retains
biallelic SNPs on LoxAfr4 autosomes 1-27, applies MAF >= 0.05 and cohort
missingness <= 0.10, then uses PLINK 1.9
`--indep-pairwise 50 5 0.2` and `--pca 10`.
The resulting LD-pruned marker panels are branch-specific.

The `.eigenvec` and `.eigenval` files are copies of the outputs from that run.
`joint_bam_pca_pc1_pc2.pdf/png` plots the first two coordinates for all
22 individuals, grouped by sampling location. Regenerate the figures with
`python3 scripts/pca_plink_22/plot_joint_bam_pca.py
results/pca/joint_bam_hardcall_20261204_095831`.

This is separate from the earlier paired-only PCA workflow in
`scripts/pca_plink_22/`. PC-axis signs are arbitrary. The 10 reported
eigenvalues alone are insufficient to calculate the fraction of total
genetic variance explained by PC1 or PC2.
