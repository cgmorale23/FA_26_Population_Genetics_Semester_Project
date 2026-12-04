# Joint-BAM ROH and downsample coverage update (2026-12-04)

- Full-depth joint hard-call ROH sensitivity analysis completed: 20 PLINK scenarios across two branches, with group and sample-level results under `results/roh/joint_bam_hardcall/20261203_090748/`.
- Baseline mean FROH: AdapterRemoval public 0.6113%, Zambia 0.2468%; fastp_merge public 0.7974%, Zambia 0.2883%.
- Five public samples were downsampled to a 9.25x target. Achieved mean depth was 9.2485–9.2505x and 1x breadth 94.53–95.05%; see `results/roh/joint_bam_downsample/five_samples_retry_20261203_225902/`.
- Downsample ROH was not complete at the time of this update; do not report it as a completed result.
- The earlier analysis-log statement that downsample BAMs were already Slate-uploaded and checksum-verified is unconfirmed in the available transfer record. Replace that status only after verifying all 10 BAMs and 10 indexes.

The full-depth and downsample coverage workflows and output tables are included in the corresponding `scripts/` and `results/` paths.
