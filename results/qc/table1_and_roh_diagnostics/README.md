Table 1 and ROH input diagnostics retained separately from the current ADMIXTURE analysis.

# Table 1 and ROH input diagnostics

The PLINK .imiss file reports per-sample missingness for the Table 1 hard-call SNP set.
The .lmiss file is summarized by the number of missing samples per site; the full file is
not included because it is large.

The GL ROH site counts are line counts from the final merged TPED files supplied to PLINK.
The converter applies MAF >= 0.05 and genotype missingness <= 0.05; it does not apply an
R2 or genotype-probability threshold.

The DS1506/DS1507 FORMAT/DP diagnostic covers 38,668,023 BCF records. This is a different
record set from the 19,958,365 fixed QC SNP sites used for the Table 1 call-rate calculation,
so it is contextual evidence and not a direct decomposition of the Table 1 missing calls.
