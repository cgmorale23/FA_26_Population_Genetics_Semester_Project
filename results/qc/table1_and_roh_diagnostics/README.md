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

## Table 1 column provenance

Mean depth is derived from the duplicate-removed AdapterRemoval sample-level
joint BAM (paired plus collapsed reads). The joint-BAM depth workflow calculates
a length-weighted mean over LoxAfr4 autosomes 1-27 with MAPQ >= 20.

Called SNP genotypes and genotype call rate use the earlier paired-only
AdapterRemoval hard-call QC set of 19,958,365 SNP sites. The archived
`table1_paired_only_hardcall.imiss` is byte-for-byte identical to
`qc/popgen/admixture_22/20261127_220121_13255737/plink/adapterremoval.qc_missing.imiss`
on Quartz. These QC SNP sites are not the marker set used in the current
joint-BAM ADMIXTURE analysis.

The original command or script that combined the depth and callability
columns into `sample_qc_table1.tsv` has not been located.
