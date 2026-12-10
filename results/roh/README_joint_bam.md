# Joint-BAM ROH and matched-depth coverage results

Full-depth hard-call ROH was run separately for two 22-sample combined-read branches: AdapterRemoval paired+collapsed and fastp_merge paired+merged. Each branch was jointly genotyped with bcftools; PLINK ROH used the resulting discrete GT calls. The cohort comprised 14 public and 8 Zambia elephants.

Baseline PLINK parameters were minimum ROH length 1,000 kb, minimum 100 SNPs, density 50 kb, maximum gap 1,000 kb, 50-SNP windows, window threshold 0.05, maximum 3 heterozygotes, and maximum 20 missing calls. The one-factor sensitivity grid varied minimum length (500/1,500 kb), minimum SNP count (50/150), window heterozygotes (1/5), and window missing calls (5/10/40). The group table has 40 rows; the baseline per-sample table has 44 rows.

Baseline mean FROH: AdapterRemoval public 0.6113%, Zambia 0.2468%; fastp_merge public 0.7974%, Zambia 0.2883%. Minimum length and tolerated window heterozygosity had large effects; changing the minimum SNP count from 50 to 150 did not change the summaries.

Five public samples (DS1506, KR0027, LO3503, NA5205, QE0870) were downsampled per branch to 9.25x. Achieved mean depth was 9.2485–9.2505x; 1x breadth was 94.53–95.05%. The downsampled joint-BAM ROH comparison is complete; see `results/roh/joint_bam_downsampled_roh/20261204_115050/`. BAM/BCF files are not stored in GitHub.
