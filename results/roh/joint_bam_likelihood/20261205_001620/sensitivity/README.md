# Full-depth joint GL-informed ROH sensitivity

Twenty PLINK ROH reports were generated: 10 one-factor-at-a-time settings for each joint-BAM branch, AdapterRemoval and fastp_merge. The inputs are the existing 22-sample TPED/TFAM files from the read-type-equivalent ANGSD/Beagle workflow. This sensitivity analysis does not rerun ANGSD or Beagle.

Beagle sites were filtered at R2 > 0.95, maximum genotype probability > 0.95 in all 22 samples, and cohort MAF >= 0.05. PLINK uses maximum-posterior Beagle genotypes, not raw genotype likelihoods.

The baseline is 1 Mb minimum ROH length, 100 minimum SNPs, and window limits of 3 heterozygotes and 20 missing calls. Other fixed settings are density 50 kb, gap 1,000 kb, 50 SNPs/window, and window threshold 0.05.

Across all 22 samples, baseline mean FROH was 2.156668% for AdapterRemoval and 2.618008% for fastp_merge. Mean FROH ranged from 0.281760% to 8.365035% for AdapterRemoval and from 0.536321% to 9.128957% for fastp_merge across the tested length and heterozygosity settings. Minimum-SNP and missing-window thresholds did not change the summaries in this dataset.

Pečnerová's original initial-QC `-sites` list/reference mask was not available and was not applied.
