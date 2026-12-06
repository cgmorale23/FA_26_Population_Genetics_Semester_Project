# Joint-BAM full-depth ADMIXTURE results

Run: Slurm job 13317552; 22 samples; AdapterRemoval and fastp_merge analyzed separately; K=2–6 with 10 replicates per K and branch.

## Files

- `admixture_cv_summary.tsv`: mean, minimum, and maximum cross-validation error across 10 replicates.
- `k2_best_replicate_Q.tsv`: individual Q estimates from the lowest-CV K=2 replicate for each branch (AdapterRemoval replicate 2; fastp_merge replicate 3).

The K=2 component labels are arbitrary. Component A is labeled as the component with high assignment in DS1506/DS1507 and LO3503/LO3505. Q values shown are from the best replicate, not averages over all replicates. The 10-replicate summaries showed stable near-0/near-1 assignment for clearly assigned samples, with intermediate Q values for the QENP samples.

## Summary

K=2 had the lowest mean CV error among tested K values in both branches (AdapterRemoval 0.61881; fastp_merge 0.61521). Mean CV error increased at K=3–6. In this panel, K=2 separates the sampled Dzanga-Sangha and Lopé individuals from sampled Kruger, Namib, and Zambian individuals; the two QENP individuals have intermediate proportions. This supports a forest–savanna ancestry contrast in the sampled panel, not a distinct Zambia-specific ancestry cluster.

This is an exploratory structure analysis. The reference panel is small and uneven, and the published initial-QC `-sites` mask was not available/applied, limiting direct comparison with published ancestry estimates. ADMIXTURE Q proportions are model-based and do not by themselves estimate admixture timing.

## Provenance and scope

Inputs were full-depth joint-BAM-derived, branch-specific LD-pruned PLINK datasets for 22 samples. Large binary PLINK files and raw ADMIXTURE P/Q outputs are not included in this compact results archive. These tables were transcribed from completed run summaries and the best-replicate Q outputs.
