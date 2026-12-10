# Downsampled joint-BAM ROH comparison

Five public elephants (DS1506, KR0027, LO3503, NA5205, QE0870) were downsampled in each branch to a target mean depth of 9.25x. Each branch was jointly genotyped with the other 17 full-depth elephants (14 public total and 8 Zambia total), then PLINK ROH was run with the baseline settings: minimum length 1,000 kb, minimum 100 SNPs, density 50 kb, maximum gap 1,000 kb, 50-SNP windows, window threshold 0.05, maximum 3 heterozygotes, and maximum 20 missing calls.

The table compares downsampled and full-depth calls for the same five public samples within each branch. Mean FROH among these five samples was 0.338183% downsampled versus 0.353727% full-depth for AdapterRemoval (mean change -0.015544 percentage points), and 0.395665% versus 0.413178% for fastp_merge (mean change -0.017513 percentage points). These are selected-sample comparisons, not cohort-wide estimates.

The comparison table and PLINK reports are under `results/roh/joint_bam_downsampled_roh/20261204_115050/`. Reproduction scripts are under `scripts/joint_bam_downsampled_roh/`. BAM and BCF files are not stored in GitHub.
