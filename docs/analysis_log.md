
# Zambia Elephant Genomics — Analysis Log

## Date: October 21, 2026 — FASTQ Transfer

**Researcher:** Camille  
**Task:** Transfer focal Zambian elephant FASTQs to shared Slate-Project storage.

### Objective
Copy eight paired-end elephant sequencing samples (16 compressed FASTQ files) from personal Slate storage to the shared project directory so both collaborators can access the data.

### File locations
- Source: `/N/slate/cgmorale/elephant_fastqs/`
- Destination: `/N/project/ZambianElephants/elephant_fastqs/`

### Script
[`transfer_fastqs.sbatch`](../scripts/transfer_fastqs.sbatch)

### Commands executed
```bash
sbatch transfer_fastqs.sbatch
```

### SLURM job information
- Job ID: `8680666`
- Memory requested: 2 GB
- CPUs: 1
- Time limit: 12 hours
- Log file: `transfer_fastqs_8680666.log`

### Results
- Status: Submitted; completion not yet verified.
- Files expected: 16 (8 paired-end samples)
- Transfer method: `rsync`

### Next steps
- Confirm successful job completion.
- Verify that all FASTQ files transferred correctly.
- Confirm Xiaoyue can access the shared directory.
- Begin FastQC analysis.

## Date: 10/26/2026

**Researcher:**   Xiaoyue

**Task:** qc and multiqc for selected 10 samples(84 runs) from PRJEB77639, 
          qc and multiqc for 8 Zambian elephant samples(8 runs), 
          test: processing fastp on all Zambian Elephant samples
          test: processing fastp on all selected PRJEB77639 samples.

### Objective
    for evaluating raw-read quality and technical heterogeneity 
    -- including :
    read length, sequencing yield, GC content, duplication, adapter content, and other FastQC metrics.
    
    for testing whether standardized common read preprocessing should be applied before alignment.

### Script
- `qc_public.sbatch`
- `zambia_samples_qc.sbatch`
- `multiqc_public_selected.sh`
- `zambia_samples_multiqc.sbatch`
- `zambia_fastp_pilot.sbatch`
- `zambia_trimmed_fastqc.sbatch`
- 
### Commands executed
```
```
### SLURM job information

### Results
Raw-read FastQC and MultiQC were completed for 84 FASTQ files representing 10 selected public elephants and 16 FASTQ files representing eight focal Zambian elephants.

| Feature | Selected public dataset | Focal Zambian dataset | Interpretation |
|---|---|---|---|
| Dataset structure | 10 individuals; 84 FASTQs from multiple sequencing runs/libraries | 8 individuals; 16 FASTQs, one R1/R2 pair per individual | Public data have substantially greater run-level complexity |
| Read length before preprocessing | Predominantly 150–151 bp; several archived FASTQs averaged ~147–150 bp | Uniform 151 bp | Public data show greater archival/preprocessing heterogeneity |
| GC content | ~40–43% | ~41–43% | Highly comparable between datasets |
| Raw-read duplication | ~12–29% | ~26–30% | Focal samples cluster near the upper end of the public range; post-alignment duplicate rates will be more informative |
| Sequencing yield | Highly variable among individuals and runs | ~138–213 million read pairs per individual; relatively uniform | Sequencing effort is substantially more heterogeneous in the public dataset |
| R2-specific poly-G pattern | Present in a subset of libraries, notably QE0870 | Present in all 8 focal R2 libraries | Stronger cohort-wide sequencing-batch signature in the focal data |
| Focal poly-G abundance | — | ~0.39–1.03% of R2 reads before preprocessing | Zambia06 exceeded the FastQC failure threshold |
| Dominant focal adapter-associated signal | — | Nextera transposase-associated sequence in Zambia01, Zambia04, and Zambia07 | Signal reached ~5–6% by read position 140 in flagged libraries |

| QC outcome | Zambia | Public | Overall interpretation |
|---|---:|---:|---|
| Adapter WARN before | 6 | 4 | Present in both datasets, more widespread across focal individuals |
| Adapter WARN after | **0** | **0** | **Uniform fastp strategy successfully removed detectable adapter signal** |
| Overrepresented before | 8 R2; 1 FAIL | ~24 WARN/FAIL | Technical sequences present in both datasets |
| Overrepresented after | **3 R2 WARN; 0 FAIL** | **8 R2 WARN; 0 FAIL** | Strong reduction in both datasets |
| Per-base content | unchanged | unchanged | Not corrected by trimming |
| Per-tile quality | essentially unchanged | essentially unchanged | Not corrected by trimming |
| Length-distribution WARN | increased | **84/84** | Expected consequence of selective trimming |

| Metric | Selected public (42 pairs) | Zambian focal (8 pairs) | Interpretation |
|---|---:|---:|---|
| Read pairs/units analyzed | 42 | 8 | 84 vs 16 FASTQs |
| Reads retained | **99.188–100.000%** | **99.017–99.645%** | Very little read loss in both datasets |
| Median reads retained | **99.948%** | ~99.4% | Public data were minimally affected overall |
| Bases retained | **97.016–99.847%** | **97.125–97.691%** | Both datasets retained the great majority of sequence |
| Median bases retained | **99.672%** | ~97.25% | More trimming was required in the focal data |
| Adapter-trimmed reads / pair | 109,506–23,498,817 | ~16.1–31.8 M | Adapter-associated sequence was present in both datasets |
| Adapter FastQC WARN after | **0** | **0** | Detectable adapter warnings were eliminated in both |
| Overrepresented-sequence FAIL after | **0** | **0** | Strong technical signals were reduced |

| QC signal | Response to conservative fastp preprocessing | Interpretation / decision |
|---|---|---|
| Adapter content | Strongly improved | Consistent with removable library-associated technical sequence |
| R2 poly-G overrepresentation | Strongly reduced | Consistent with a sequencing-associated artifact targeted by poly-G trimming |
| Per-base sequence content | Largely unchanged | Not primarily caused by adapter/poly-G contamination; no justification for more aggressive trimming |
| Per-tile sequence quality | Largely unchanged | Consistent with flow-cell/tile-level sequencing effects that trimming cannot correct |
| Sequence-length distribution | More warnings after fastp | Expected consequence of selective trimming; not considered evidence of poorer read quality |
| Read/base retention | High in both datasets | Conservative preprocessing removed targeted technical sequence without extensive read loss |
| Sequencing-depth heterogeneity | Not addressed by fastp | Must be evaluated after mapping; potential public-data downsampling should be considered separately |


### Methodological decisions

The raw-read QC indicates technical heterogeneity between and within the public and focal datasets. Public sequencing runs vary substantially in total sequencing yield and show evidence of heterogeneous archival or preprocessing histories, whereas the focal Zambian data are more uniform in read length and sequencing yield. Both datasets nevertheless show broadly comparable GC composition and contain sequencing- or library-associated FastQC signals.

The focal fastp pilot demonstrates that conservative adapter and poly-G trimming can remove identifiable technical sequence while retaining more than 99% of reads. A final decision is still required on whether this preprocessing should be applied uniformly to the complete focal and public cohort. To evaluate this consistently, the same fastp parameters will next be tested across all 42 paired sequencing units (84 FASTQs) from the selected public dataset, followed by repeat FastQC/MultiQC assessment.

Sequencing depth will be treated separately from read preprocessing. Standardized trimming can reduce preprocessing heterogeneity but cannot eliminate depth-dependent bias in ROH detection. After alignment, actual mapped depth will therefore be estimated for all focal and public individuals before determining whether public genomes should be computationally downsampled.

For ROH sensitivity analysis, selected public elephants may be analyzed both at their original mapped depth and after downsampling to coverage comparable to the focal elephants. ROH estimates from these depth-matched datasets can then be compared with estimates from the same individuals at original depth to isolate the effect of sequencing depth while holding the analysis pipeline constant. Published ROH estimates from Pečnerová et al. will provide an additional external benchmark, but differences between published and newly generated ROH estimates cannot be attributed solely to sequencing depth because the published study used its own genotype filtering, imputation, and ROH-calling framework.

### Next steps
- Add Namibian elephant samples into the integrated framework and do comparison analysis.
- Compare pre- and post-fastp QC metrics for the public dataset and make a final cohort-wide preprocessing decision.
- Prepare the LoxAfr4 reference(✅) and construct a mapping manifest with sequencing-unit-specific read groups and biological-individual sample IDs.（✅）
- Align the eight focal and 10 selected public elephants using the same mapping and post-alignment QC workflow.
- Estimate actual mapped depth, coverage breadth, mapping rate, duplicate rate, and related post-alignment metrics for every individual.
- Determine depth-matching targets only after the observed focal coverage distribution is known.
- For selected public individuals, compare ROH estimates at original depth and at downsampled depth to quantify coverage-dependent ROH bias.
- Compare newly generated ROH estimates with published African-elephant ROH summaries while explicitly accounting for methodological differences.

## Date: 10/27/2026

**Researcher:**   Xiaoyue
**Task:**  qc and multiqc for 4 Namibian elephant samples(4 runs), 
          test: processing fastp on all Namibian Elephant samples and re-check qualification

### Objective
    for evaluating raw-read quality and (technical heterogeneity) 
    -- including :
    read length, sequencing yield, GC content, duplication, adapter content, and other FastQC metrics.
    
    for testing whether standardized common read preprocessing should be applied before alignment.

### Script
- 'namibia_raw_fastqc.sbatch'
- 'namibia_raw_multiqc.sbatch'
- 'namibia_fastp.sbatch'
- 'namibia_post_fastp_fastqc.sbatch'


### Results
| FastQC metric | Raw | Post-fastp | Change | Interpretation |
|---|---:|---:|---|---|
| Per-base sequence content | **8 FAIL** | **8 FAIL** | No change | Systematic sequence-composition pattern; not caused by adapter/poly-G |
| Per-sequence GC content | **3 WARN** | **3 WARN** | No change | Mild GC-distribution signal persists |
| Overrepresented sequences | **4 WARN** | **0** | **Resolved** | R2-specific technical sequences were successfully removed |
| Adapter Content | 0 | 0 | No issue detected | No FastQC-level adapter warning in either condition |
| Per-tile sequence quality | 0 | 0 | No issue detected | No evident tile-quality problem |
| Sequence Length Distribution | **8 WARN** | **8 WARN** | No change in status | Already variable in archived raw FASTQs; therefore not solely introduced by fastp |


| Metric | Namibia |
|---|---:|
| Individuals | 4 |
| PE units | 4 |
| FASTQs | 8 |
| Reads retained | **99.903–99.932%** |
| Median reads retained | **99.918%** |
| Bases retained | **99.692–99.735%** |
| Median bases retained | **99.701%** |
| Adapter-trimmed reads / pair | 262,752–1,158,816 |
| Raw R2 poly-G | **4/4 WARN, 0.107–0.157%** |
| Post-fastp overrepresented sequences | **0 WARN / 0 FAIL** |


 
## Date: 11/2/2026

**Researcher:**   Xiaoyue
**Task:**  Sensitivity analysis on QC on three branches

### Objective
While reviewing our initial QC pipeline against the workflow used by Pečnerová et al.(STAMPEDE workflow), It is noticed that our initial preprocessing used fastp rather than AdapterRemoval, and it included poly-G trimming but did not merge overlapping paired-end reads. In contrast, the published PALEOMIX workflow used AdapterRemoval with overlapping-read collapsing and did not explicitly include poly-G trimming.

To evaluate whether these differences affect downstream results, we set up three parallel preprocessing sensitivity experiments:

Current fastp (merge OFF): Adapter and poly-G trimming, retaining reads as paired-end.

fastp (merge ON): The same adapter and poly-G trimming, with overlapping read pairs merged into single reads. Unmerged pairs are retained.

AdapterRemoval (Pečnerová-style): Adapter trimming and overlapping-read collapsing using the settings specified in their published PALEOMIX configuration, without an additional poly-G trimming step.

The goal is to assess whether the preprocessing choices influence mapping statistics, effective coverage, variant calling, and ultimately ROH inference. This will help us determine which approach is most appropriate while evaluating sensitivity to the published methodology.

### Script
fastp_merge_on.sbatch
fastp_merge_on_fastqc.sbatch
adapterremoval_pecnerova.sbatch
adapterremoval_post_fastqc.sbatch


| Metric | Current fastp | fastp merge ON | AdapterRemoval |
|---|---:|---:|---:|
| Sequencing units | 54 | 54 | 54 |
| Adapter trimming | Yes | Yes | Yes |
| Poly-G trimming | Yes | Yes | No explicit trimming |
| Overlapping-read merging | OFF | ON | ON (collapse) |
| Public samples: mean merge/collapse rate | — | 13.91% | 18.93% |
| Namibia: mean merge/collapse rate | — | 43.36% | 53.37% |
| Zambia: mean merge/collapse rate | — | 23.21% | 28.55% |
| R2 files with FastQC poly-G overrepresentation signals | Not yet consolidated | 17/54 | 40/54 |


Note: AdapterRemoval consistently produced higher read-collapsing rates than fastp. This is consistent with differences in their overlap-detection criteria: AdapterRemoval permits shorter overlaps (11 bp by default) and uses a more permissive mismatch threshold (--mm 3), whereas fastp requires at least 30 bp of overlap and applies stricter mismatch limits by default. Therefore, the higher collapse rate should not be interpreted as evidence of superior preprocessing quality without examining downstream mapping and genotype-level metrics.


## Date: 11/2/2026

**Researcher:**   Xiaoyue
**Task:**  BWA-MEM alignment and PALEOMIX cleanup across three preprocessing branches

### Script
mapping_align_cleanup.sbatch
qc/mapping/master_mapping_manifest.tsv
qc/mapping/current_fastp_mapping.tsv
qc/mapping/fastp_merge_mapping.tsv
qc/mapping/adapterremoval_mapping.tsv

### Results
Complete and validate BWA-MEM alignment and PLAEOMIX cleanup across three preprocessing sensitivity branches (11/05)

Successfully extracted all 270 expected mapping records from 305 SLURM output logs.

- `current_fastp`: 54/54 BAMs
- `fastp_merge`: 108/108 BAMs
- `adapterremoval`: 108/108 BAMs

All BAMs passed `samtools quickcheck` and had corresponding index files.

| Branch | Read type | Units | Primary mapped | Properly paired |
|---|---|---:|---:|---:|
| Current fastp | Paired | 54 | 98.7151% | 94.7862% |
| fastp merge ON | Paired | 54 | 98.6253% | 94.4504% |
| fastp merge ON | Merged | 54 | 98.4097% | N/A |
| AdapterRemoval | Paired | 54 | 98.6756% | 94.4728% |
| AdapterRemoval | Collapsed | 54 | 98.4892% | N/A |

Initial post-alignment QC has been completed for all 270 BAMs across the three preprocessing branches. Primary mapping rates were consistently high (98.41–98.72%), and properly paired rates ranged from 94.45% to 94.79% for paired-end alignments. 

These preliminary results suggest broadly comparable overall alignment performance among the preprocessing strategies. 

However, read-type-specific mapping rates are not directly equivalent because merging/collapsing changes the composition of the remaining paired-read subsets. Further sample-level MAPQ, mismatch, and coverage analyses are needed to evaluate alignment quality and potential reference-mapping bias.

**2. Singleton-rate analysis**
Run-to-run variation in singleton rates was observed across multiple public elephant samples.

Under `current_fastp`, the largest within-sample ranges were observed in DS1507 (0.574 percentage points) and DS1506 (0.516 percentage points).

Comparing `fastp_merge` and `adapterremoval`, AdapterRemoval showed a smaller within-sample singleton-rate range in 7 of the 9 samples with multiple sequencing units. However, the remaining paired-read populations differ between preprocessing branches, so this does not establish superior alignment quality.


### Next step
post-alignment processing, mapping quality assessment and preprocessing sensitivity evaluation


## Date: 11/05/2026 — 64-window pilot mapping QC

**Task:** Pilot mapping QC and soft-clipping assessment using reads sampled from 64 genomic windows.

### Script

`extract_mapping_flagstats.py`
`unit_mapping_flagstat.tsv`, 
`mapping_qc_pilot.py`
`mapping_qc_worker.py` 
`mapping_qc_pilot.sbatch`

### Results

| Branch | Read type | Sampled reads | MAPQ ≥20 | MAPQ ≥30 | Soft-clipped reads | Soft-clipped bases |
|---|---|---:|---:|---:|---:|---:|
| AdapterRemoval | Paired | 2,078,595 | 97.67% | 97.41% | 5.49% | 1.46% |
| Current fastp | Paired | 2,364,844 | 97.67% | 97.41% | 5.25% | 1.36% |
| fastp merge ON | Paired | 2,157,082 | 97.67% | 97.41% | 5.40% | 1.38% |
| AdapterRemoval | Collapsed | 145,223 | 97.14% | 96.58% | 13.46% | 6.80% |
| fastp merge ON | Merged | 104,557 | 97.12% | 96.58% | 3.74% | 0.88% |

**Interpretation:** This was a window-based sample, not a whole-BAM assessment. These values are preliminary and should not be used as the final mapping QC results.

## Date: 11/06/2026 onward — Full-BAM mapping QC and soft-clipping screening

**Task:** Assess mapping quality and clipping across the complete BAMs for all 54 sequencing units in each preprocessing branch.

### Script

- `mapping_qc_full.py`
- `mapping_qc_full_scan.c`
- `mapping_qc_full.sbatch`
- `mapping_qc_length_diagnostic.sbatch`

### Results: paired BAMs

| Branch | Units | MAPQ ≥20 | MAPQ ≥30 | MAPQ ≥40 | Soft-clipped reads | Soft-clipped bases |
|---|---:|---:|---:|---:|---:|---:|
| AdapterRemoval | 54 | 92.60% | 90.97% | 90.29% | 6.82% | 2.01% |
| Current fastp | 54 | 92.09% | 90.36% | 89.63% | 6.96% | 2.01% |
| fastp merge ON | 54 | 92.44% | 90.72% | 89.99% | 6.96% | 2.00% |

Across paired BAMs, the three branches had similar MAPQ distributions and soft-clipped-base percentages. The full-BAM results differ from the 64-window pilot: the pilot reported higher MAPQ ≥20 percentages (about 97.7%) and lower paired-read soft-clipping (about 5.3–5.5%). The full-BAM screening is the appropriate basis for final conclusions; the difference also indicates that the window sample did not represent the full-BAM distribution.

Soft-clipped reads varied among cohorts. In paired BAMs, public samples had approximately 6.98–7.40% soft-clipped reads, Namibia 5.20–5.54%, and focal Zambia 3.81–5.57% across branches.

### Results: collapsed and merged single-end BAMs

| Branch / read type | Units | MAPQ ≥20 | MAPQ ≥30 | Soft-clipped reads | Soft-clipped bases |
|---|---:|---:|---:|---:|---:|
| AdapterRemoval collapsed | 54 | 83.03% | 80.93% | 19.47% | 8.65% |
| fastp merge ON merged | 54 | 84.95% | 83.11% | 6.79% | 1.55% |

These read types show larger differences than the paired BAMs. Their results should be interpreted separately because AdapterRemoval collapsed reads and fastp merged reads are different preprocessing products. AdapterRemoval collapsed-read clipping was especially high in the public cohort (26.65% of reads; 12.04% of bases), compared with Namibia (5.84%; 1.69%) and focal Zambia (7.84%; 3.22%).

### Read-pair diagnostic

A targeted diagnostic was available for one public unit, KR0116 / ERR14017898, with 50 sampled reads per stratum. In the 250–269 bp low-clipping stratum, 94% of sampled reads were merged by fastp; in the matching high-clipping stratum, 8% were merged, while 56% mapped as proper pairs, 26% mapped to different references, and 10% had one or both reads unmapped. This is a one-unit, stratified diagnostic and should not be generalized to the full cohort.

`missing_flagstat_logs.tsv` contains only its header, indicating no missing flagstat entries in this summary.

### Output Files

Post-alignment mapping results are stored under `results/mapping/post_alignment/`.

- `summary/`: mapping-rate, flagstat, singleton, pilot, and other summary TSVs.
- `full_bam_qc/paired/` and `full_bam_qc/single/`: full-BAM summary tables.
- `length_diagnostic/`: length diagnostic TSVs.
- `readpair_diagnostic/KR0116__ERR14017898/summary.tsv`: one-unit stratified diagnostic.
- `pilot/mapping_qc_pilot_windows.bed`: windows used for the 64-window pilot.

### Next steps

- Use the full-BAM screening as the final basis for mapping QC; retain the 64-window results as a clearly labeled pilot.
- Review overall mapping-rate and depth/breadth summaries separately; those measures are not included in the attached tables.
- Expand the read-pair/clipping diagnostic beyond KR0116 before making cohort-wide claims about read-level outcomes.
- **Library-group note:** The Pečnerová replication track will follow their cleanup approach for comparability. Their handling may combine independently prepared libraries when marking duplicates. Keep the library-aware track separate and mark duplicates within verified physical libraries; resolve the Uganda sample library assignments before treating those groups as confirmed.


### Date: 11/09/2026 — Full-genome depth and breadth baseline

**Task**: Summarize full-genome depth and breadth for BAMs across all preprocessing branches, grouped by sample and read type.

**Method**
- Processed 110 sample × branch × read-type groups from the current unit BAMs.
- Used MAPQ ≥20 and included reads carrying the duplicate flag.
- Calculated coverage across the 3,271,792,967 bp reference.
- Breadth is the percentage of reference bases covered by at least one read; mean depth is the average aligned-read coverage across the reference.
- These are pre-duplicate-cleanup baseline results. They do not represent the depth available to genotype or ROH analyses after cleanup.

### Results
Paired-read breadth was generally high, but mean depth varied substantially among samples. In the AdapterRemoval paired group, focal Zambia samples had 93.85–94.56% breadth and 8.42–12.08× mean depth. Public samples had 92.81–94.95% breadth, but depth ranged from 6.18× to 154.74×.

KR0138 had the highest observed AdapterRemoval paired mean depth at 154.74×, combining five BAMs. This is the average across the reference, not the depth at every position. Its breadth was 94.95%, so about 5% of reference bases had no reads at the ≥1× threshold.

Lower mean depth did not always mean narrow genomic coverage. For example, QE0870 had 10.00× mean depth and 94.29% breadth; LO3505 had 6.18× and 92.81%. Breadth at ≥1× does not establish that sites meet genotype-calling depth or quality thresholds.

The output contains 110 sample-level rows and 15 cohort summary rows.
Output files generated under:

qc/mapping/post_alignment/full_genome_depth_breadth/run_20261108_203808/
- full_genome_depth_breadth_by_sample.tsv
- full_genome_depth_breadth_by_cohort.tsv
- tasks/: 110 per-group task outputs
  
### Interpretation and next steps
- Treat these tables as the pre-cleanup coverage baseline rather than the post-cleanup effective depth.
- Duplicate cleanup is currently running and has not finished. When it completes, check the Slurm state, logs, and expected output BAMs before interpreting its results.
- Recalculate depth and breadth on the cleanup outputs using the same reference and MAPQ threshold. Compare pre- and post-cleanup results by sample, branch, and read type.
- For genotype and ROH decisions, also inspect genotype depth/quality and callable-site summaries; mean depth and 1× breadth alone are not sufficient.
- Keep library-aware cleanup results separate from the Pečnerová replication track until library assignments and cleanup groupings are documented.


## Date: 11/10/2026 - Onward

**Task** 
Duplicate marking, removal and Zambian autosomal coverage

Complete and validate duplicate-marked BAMs for the eight focal Zambian elephants, then summarize post-cleanup coverage across the 27 complete autosomes.

**Note** Why we used two duplicate-marking tracks
The public samples have multiple sequencing runs as they mentioned with old sequencing batches and newly sequenced batches, along with newly constructed libraries, but the available metadata do not reliably establish which runs came from the same physical library. We therefore kept two analyses separate:
- Pečnerová-replication track: pool a sample’s sequencing units within each preprocessing branch and read type as one Library1 group before duplicate marking. E.g. Group1: AdapterRemoval - paired BAM of Zambia01（ This track basically serves replication, it is an explicit grouping assumption, not confirmation that all runs were prepared from one physical library.
- Library-aware track: mark duplicates separately within verified physical-library groups. Samples whose library assignments are unresolved are withheld from this track until the metadata are verified(but in our case there is little chance to complete...)
For Zambian samples it is going to generate only one set of data because they weren't separated into different lanes during sequencing, so we don't need to consider the issue of "a unified library".

Alignment and duplicate-marking workflow
Reads were aligned to LoxAfr4 with BWA-MEM. Within each sample, branch, read type, and selected grouping track, input BAMs were combined before duplicate marking. Paired reads were name-sorted, processed with samtools fixmate -m, coordinate-sorted, and duplicate-marked with samtools markdup. Collapsed single-end reads were coordinate-sorted and processed with PALEOMIX rmdup_collapsed; merged single-end reads were coordinate-sorted and duplicate-marked with samtools markdup.

The resulting BAMs retain reads and flag duplicates; this step marks duplicates rather than removing records. Outputs were indexed and checked with samtools quickcheck, and record counts were checked before and after processing.

Zambia results: Pečnerová-replication track
All 40 expected Zambia BAM outputs (eight individuals across the available branch/read-type combinations) were generated, and the BAM integrity checks passed. Coverage below is calculated after duplicate marking over the 27 complete autosomes; each row summarizes eight individuals.

| Branch | Read type | n | Median depth (×) | Depth range (×) | Median breadth at ≥1× |
|---|---|---:|---:|---:|---:|
| AdapterRemoval | Collapsed | 8 | 2.302 | 1.408–3.154 | 85.567% |
| AdapterRemoval | Paired | 8 | 6.846 | 5.956–8.222 | 94.807% |
| Current fastp | Paired | 8 | 10.075 | 8.552–12.450 | 94.985% |
| fastp merge ON | Merged | 8 | 1.675 | 1.038–2.414 | 77.623% |
| fastp merge ON | Paired | 8 | 7.446 | 6.477–8.873 | 94.891% |

After an initial review of these QC metrics, we decided to align duplicate handling with Pečnerová et al.’s approach by physically removing duplicate-flagged reads before downstream analyses.

The paired-read branches have similar median breadth (about 94.8–95.0%), while current fastp has higher median depth in this set. 

**Note** Merged and collapsed BAMs represent reads retained in those separate preprocessing products, so their depth and breadth should be interpreted separately from paired BAMs and not added as if they were independent whole-library coverage estimates.


### Output and next steps

The Zambia autosome-coverage summary is at qc/mapping/post_alignment/pecnerova_zambia_autosome_coverage_20261112/pecnerova_zambia_autosome_coverage.tsv

Zambian elephants dedup-BAM:
/N/scratch/xta1/ZambiaElephants/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova/adapterremoval/dup_cleanup/
/.../pecnerova/current_fastp/dup_cleanup/
/.../pecnerova/fastp_merge/dup_cleanup/


- Finish and validate the remaining public-sample cleanup tasks, then calculate coverage with the same autosome and filtering definitions.
- Run the library-aware track only for groups with verified library assignments; keep its outputs distinct from the replication track.
- Before ROH analysis for Zambian samples, evaluate genotype-level depth/quality and callable sites; mean depth and 1× breadth alone do not establish genotype reliability.



### Scripts
/N/scratch/xta1/ZambiaElephants/slurm/scripts/mapping_align_cleanup.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/duplicate_cleanup_all_bams.py
/N/scratch/xta1/ZambiaElephants/slurm/scripts/duplicate_cleanup_array.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/duplicate_cleanup_array_manager.py
/N/scratch/xta1/ZambiaElephants/slurm/scripts/submit_duplicate_cleanup_arrays.sh
/N/scratch/xta1/ZambiaElephants/slurm/scripts/duplicate_cleanup.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/pecnerova_zambia_autosome_coverage.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/full_bam_depth_breadth_array.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/full_bam_depth_breadth_array.py
/N/scratch/xta1/ZambiaElephants/slurm/scripts/full_bam_depth_breadth.py
/N/scratch/xta1/ZambiaElephants/slurm/scripts/mapping_qc_full.sbatch
/N/scratch/xta1/ZambiaElephants/slurm/scripts/mapping_qc_full.py
/N/scratch/xta1/ZambiaElephants/slurm/scripts/mapping_qc_full_scan.c /N/scratch/xta1/ZambiaElephants/slurm/scripts/pecnerova_zambia_remove_duplicates.sbatch


## Date: 11/14/2026 Zambian dedup-BAMs have been uploaded to shared slate space.

/N/project/ZambianElephants/



## Date: 11/15/2026 - Zambia genotype calling and genotype-depth QC  -- Issues!

**Task** 
Generate branch-specific Zambia genotype calls from duplicate-removed BAMs and assess callability, allele-frequency sensitivity, and genotype depth before ROH analysis.

**Objective**
Create initial genotype-call sets for the eight focal Zambia elephants in each preprocessing branch. Keep branches separate so preprocessing effects can be evaluated, and quantify the support behind hard-called genotypes before applying any genotype filters or running ROH.

**Scripts**
- genotype_call_zambia_array.sbatch
- submit_genotype_call_zambia.sh
- aggregate_genotype_call_zambia.sh
- genotype_qc_zambia.py
- genotype_qc_zambia.sbatch
- submit_genotype_qc_zambia.sh
- aggregate_genotype_qc_zambia.sh
- genotype_dp_bins_zambia.py
- genotype_dp_bins_zambia.sbatch
- submit_genotype_dp_bins_zambia.sh
- aggregate_genotype_dp_bins_zambia.sh

  
**Method**
Genotype calls were generated separately for adapterremoval, current_fastp, and fastp_merge, jointly across Zambia01–Zambia08 within each branch. Paired and collapsed/merged BAMs for the same individual were supplied to bcftools mpileup using read-group mappings, without first writing a pooled BAM. Calls were restricted to the 27 autosomes and biallelic SNPs.

The calling settings were BCFtools 1.17, minimum mapping quality 30, minimum base quality 25, --per-sample-mF, and the multiallelic caller. FORMAT/DP and FORMAT/AD were retained. No MAF threshold, genotype-depth mask, imputation, or reference-reliability mask was applied in this initial call set. Duplicate-flagged records had already been physically removed from these BAMs.

Genotype QC was summarized over the variant records in each branch-level BCF. Therefore, the reported call rate is the fraction of those variant records with a called GT; it is not a genome-wide callable-site rate. DP-bin summaries likewise describe called genotypes at these variant records and do not represent coverage across every genomic base. The DP analysis was diagnostic only and did not modify the BCFs.

| Branch | Samples | Biallelic SNP records | Sites called in all 8 samples | Per-sample call-rate range |
|---|---:|---:|---:|---:|
| AdapterRemoval | 8 | 10,281,820 | 96.55% | 98.54–99.08% |
| Current fastp | 8 | 10,609,730 | 96.76% | 98.61–99.14% |
| fastp merge ON | 8 | 10,239,834 | 96.62% | 98.57–99.09% |


The branch-level BCFs and indexes are under qc/genotypes/zambia_pecnerova_track/20261115_013407/<branch>/. The combined genotype-QC tables are under qc/genotypes/zambia_pecnerova_track/20261115_013407/genotype_qc/20261115_144504/.
MAF sensitivity
MAF was calculated from hard-called alleles among called genotypes. The table reports the number of variant records retained at each threshold.

| Branch | MAF ≥0 | MAF ≥0.05 | MAF ≥0.10 | MAF ≥0.125 |
|---|---:|---:|---:|---:|
| AdapterRemoval | 10,281,820 (100.00%) | 9,778,937 (95.11%) | 6,161,272 (59.92%) | 6,151,153 (59.83%) |
| Current fastp | 10,609,730 (100.00%) | 10,116,659 (95.35%) | 6,293,297 (59.32%) | 6,283,637 (59.23%) |
| fastp merge ON | 10,239,834 (100.00%) | 9,741,687 (95.14%) | 6,141,073 (59.97%) | 6,131,283 (59.88%) |

With eight diploid individuals, the smallest non-zero MAF among called genotypes is at least 1/16 (6.25%). Thus, the 0.05 threshold mainly removes records whose called genotypes are monomorphic in this eight-sample set; thresholds of 0.10 and 0.125 remove substantially more low-frequency variation. These are sensitivity results, not a final MAF decision.
Genotype-depth diagnostics

| Branch | Called genotypes with DP <5, range across samples | Called genotypes with DP <10, range across samples |
|---|---:|---:|
| AdapterRemoval | 4.34–16.60% | 34.06–71.62% |
| Current fastp | 3.96–16.29% | 33.12–71.41% |
| fastp merge ON | 4.25–16.59% | 34.10–71.75% |

A substantial share of hard-called genotypes at variant records has DP below 10, with clear variation among individuals. These calls should not be treated as equally certain. At the same time, this summary alone does not justify a blanket DP cutoff: masking low-DP calls will increase missingness and may affect ROH estimates. The DP-bin tables are in the timestamped genotype_qc/dp_bins_<run_id>/ directory under the genotype-call run.


**Interpretation and next steps**
- Treat these BCFs as initial hard-call inputs for QC and sensitivity analysis, not as final ROH-ready genotypes.
- Compare ROH outcomes under explicitly documented genotype-depth masks (including no mask and candidate DP thresholds) and MAF thresholds; report how many sites and genotypes each choice removes.
- Assess genotype quality and allele balance alongside DP before selecting filters. Do not infer genome-wide callability from the variant-only call-rate statistic.
- The present BCFs contain hard GTs, DP, and AD; they do not contain the ANGSD genotype-likelihood input used for the Pečnerová et al. imputation workflow. A likelihood-based analysis would require a separate GL-generation workflow and a suitable, verified reference panel.
- After choosing and documenting the filtering sensitivity set, run ROH on the 27 autosomes for each branch and compare individual-level FROH and ROH length distributions.


## Date: 11/16/2026 — Zambia hard-call baseline ROH

**Task** 
Run an initial PLINK 1.9 ROH analysis on the eight focal Zambia elephants, separately for each preprocessing branch.

**Objective**
Establish an unmasked hard-call baseline and record how ROH calls vary among AdapterRemoval, current fastp, and fastp merge ON. This is an exploratory preprocessing comparison, not a final ROH result.

### Script and inputs
- Server script: slurm/scripts/roh_hardcall_baseline.sbatch
- Input BCFs: qc/genotypes/zambia_pecnerova_track/20261115_013407/<branch>/<branch-specific raw biallelic-SNP BCF>
- Run directory: qc/roh/hardcall_baseline/20261116_222813/
- PLINK: v1.9.0-b.7.7 64-bit (22 Oct 2024)
- SLURM job: 12942479 (completed successfully; elapsed 8m55s)
  
### Method
For each branch, the BCF was restricted to the 27 autosomes (chr1–chr27), renamed to PLINK chromosome codes 1–27, and converted to PLINK binary format. PLINK ROH calling used --homozyg --homozyg-window-het 3 --homozyg-window-missing 20; other ROH parameters remained at PLINK 1.9 defaults. The analysis used the initial hard-call genotypes without a DP mask, MAF filter, or imputation. The BCFs had been generated from duplicate-removed BAMs.

### Results

| Branch | Samples | ROH segments | Individuals with ≥1 ROH | Mean FROH (%) |
|---|---:|---:|---:|---:|
| AdapterRemoval | 8 | 23 | 8 | 0.127671 |
| Current fastp | 8 | 1 | 1 | 0.004945 |
| fastp merge ON | 8 | 25 | 7 | 0.135758 |


Per-individual segment counts, total ROH length, and FROH are in results/roh/zambia_hardcall_baseline/20261116_222813/roh_by_sample.tsv.

FROH (%) was calculated as total called ROH length divided by the total length of the 27 autosomes (2,663,685,809 bp), multiplied by 100.

The branch-level ROH counts differ substantially under identical calling settings. The observed difference cannot be attributed to merging alone: branch-specific preprocessing, read composition, and resulting hard calls all differ. Sample-level missingness was broadly similar across branches (approximately 0.9–1.5% missing variant genotypes), so the branch-level ROH contrast is not explained by a large difference in overall missingness alone. This baseline has no genotype-quality/depth masking and should not be interpreted as a definitive estimate of inbreeding.

### Outputs
- <branch>.roh.hom.indiv: compact individual-level ROH summaries.
- <branch>.roh.hom: ROH segment calls.
- <branch>.roh.hom.summary: PLINK per-variant summary; very large files, retained on scratch rather than versioned in GitHub.
- <branch>.bed/.bim/.fam: intermediate PLINK datasets, retained on scratch rather than versioned in GitHub.
- Compact cross-branch summary: results/roh/zambia_hardcall_baseline/20261116_222813/roh_by_sample.tsv.
  
### Next steps
- Compare ROH after explicitly documented DP masks and MAF thresholds; report the number of sites and genotypes removed at each setting.
- Evaluate genotype quality and allele balance before selecting a primary filter set.
- Compare individual FROH and segment-length distributions across branches and filtering choices.
- Treat the current hard-call analysis as a sensitivity baseline; decide separately whether to develop a genotype-likelihood workflow with a suitable reference panel.


## Date: 11/23/2026 — Zambia ROH branch comparison and sensitivity analyses

**Researcher:** Xiaoyue

**Task:** Investigate ROH differences among AdapterRemoval, current fastp (merge OFF), and fastp merge ON; evaluate genotype-depth, MAF, and PLINK parameter sensitivity.

### Objective

Quantify the branch-level ROH differences under a shared baseline, examine whether genotype discordance and depth support may contribute, and record the next steps for the public dataset and depth-matched comparisons.

### Baseline method

- Eight Zambia elephants (Zambia01–Zambia08); branch-specific autosomal biallelic-SNP hard-call BCFs.
- BCFtools 1.17 calls used minimum mapping quality 30 and base quality 25, retaining FORMAT/DP and FORMAT/AD. No genotype likelihoods or imputation were used.
- PLINK 1.9 ROH settings: `--homozyg --homozyg-window-het 3 --homozyg-window-missing 20`; other ROH parameters were defaults, including minimum length 1 Mb and minimum 100 SNPs.
- FROH (%) = total called ROH length / 27-autosome length (2,663,685,809 bp) × 100.

| Branch | ROH segments | Individuals with ≥1 ROH | Mean total ROH (kb/individual) | Mean FROH (%) | Median FROH (%) |
|---|---:|---:|---:|---:|---:|
| AdapterRemoval | 23 | 8/8 | 3,400.77 | 0.127671 | 0.140724 |
| Current fastp, merge OFF | 1 | 1/8 | 131.72 | 0.004945 | 0 |
| fastp merge ON | 25 | 7/8 | 3,616.15 | 0.135757 | 0.134945 |

AdapterRemoval and fastp merge ON produced broadly similar cohort-level baseline estimates. Current fastp merge OFF was a marked outlier. This comparison does not isolate merging as the sole cause: the branches differ in read processing, read representation, alignments, and resulting genotype evidence. Similar overall missingness does not rule out localized genotype differences that split or join ROH segments.

### Genotype-discordance and depth investigation

Pairwise comparisons found substantial differences at shared variant records. Current fastp versus fastp merge ON shared 10,134,190 autosomal variant records and had 409,130 sample-site comparisons with different called GTs, plus one-sided missing calls. These are sample-site comparisons across eight individuals, not unique genomic positions.

Discordance was enriched when DP differed between branches or was low on either side. For current fastp versus merge ON, jointly called sites with both branches in DP 5–9 had 0.252% discordance; the DP ≥10 versus DP <5 stratum had 34.85% discordance but was small. Discordance remained 0.423% when both branches were DP ≥10, so depth imbalance is relevant but does not explain all GT disagreement.

AD summaries showed both weakly supported and allele-skewed calls among discordant GTs; they do not establish that one branch is universally more reliable. Most discordant sites were outside called ROH intervals, but discordant genotypes within an interval can still affect PLINK windows and segment boundaries. These findings make genotype evidence a plausible mechanism, not a proven single cause of the branch-level ROH difference.

### DP, MAF, and PLINK parameter sensitivity

An initial analysis varied genotype masking (none, DP<5 masked, DP<10 masked) and MAF threshold (none, ≥0.05, ≥0.10, ≥0.125). The DP<10 mask strongly reduced called-genotype availability. A prior genotype-count summary incorrectly treated allele counts as genotype counts; corrected call-rate values were used. This correction did not change the ROH calls.

A completed factorial PLINK grid evaluated 1,296 combinations: 3 branches × 2 DP masks (none/ge5) × 2 MAF filters (none/ge005) × minimum ROH length (500/1,000/1,500 kb) × minimum SNP count (50/100/150) × window heterozygotes (1/3/5) × window missingness (5/10/20/40). The exact baseline setting is included.

Marginal mean FROH (%) across the other tested factors:

| Parameter | Levels | AdapterRemoval | Current fastp | fastp merge ON |
|---|---|---:|---:|---:|
| Minimum ROH length | 500 / 1,000 / 1,500 kb | 1.5362 / 0.2629 / 0.0788 | 0.8859 / 0.0924 / 0.0142 | 1.6731 / 0.2713 / 0.0690 |
| Window heterozygotes | 1 / 3 / 5 | 0.0417 / 0.4816 / 1.3547 | 0.0098 / 0.2052 / 0.7775 | 0.0560 / 0.5241 / 1.4334 |
| Window missing calls | 5 / 10 / 20 / 40 | 0.3065 / 0.5161 / 0.7867 / 0.8945 | 0.1651 / 0.2727 / 0.4136 / 0.4720 | 0.3319 / 0.5595 / 0.8414 / 0.9518 |

Changing minimum SNP count from 50 to 100 to 150 did not change branch-level summaries in this grid. The tested calls were not limited by this threshold in these scenarios; this is specific to this dataset and grid.

The largest sensitivities were minimum ROH length and tolerated window heterozygotes. More permissive window settings detect more and longer segments, but can also admit less-stringent runs. These sensitivity results alone do not determine the primary setting. Marginal means average across factorial strata; use the exact baseline row and scientifically justified settings for interpretation.

### Interpretation and limitations

- The current fastp merge-OFF baseline is a marked outlier under shared PLINK settings. The full grid raises ROH estimates under permissive settings for all branches, while retaining branch differences.
- Merging changes read representation and usable evidence; genotype comparisons show differences in GT, DP, and AD support between branches.
- AdapterRemoval and fastp merge ON are closer in baseline ROH totals. This does not establish which is biologically more accurate. AdapterRemoval remains a reasonable primary candidate because it follows the Pečnerová-style preprocessing, pending QC and sensitivity review.
- Baseline FROH is based on hard calls without imputation and a 1 Mb minimum ROH length; it is not directly comparable to estimates from different genotype-likelihood, imputation, and ROH workflows.
- Eight individuals make this an exploratory analysis, not a population-wide estimate.

### Public BAM status and next steps

The 110-row public-track plan included both public and Zambia samples. All 110 expected duplicate-marked BAMs and indexes passed file, `samtools quickcheck`, and `samtools idxstats` checks. These checks establish readability, not biological validity or physical duplicate removal. The `dupmark` outputs retain records with duplicates marked; downstream duplicate removal must explicitly exclude duplicate-flagged alignments and write/index separate outputs.

Next work proceeds in two coordinated tracks:
**The BAM generation for all public samples is completed today!**

1. **Full-depth public dataset:** process selected public BAMs through duplicate removal, genotype calling, QC, and ROH using the same workflow as Zambia. Keep public outputs separate and retain verified library-group assignments.
2. **Depth-matched comparison:** estimate post-dedup autosomal coverage for Zambia and public individuals before choosing a target. Apply a consistent sampling fraction to each sample/branch's component BAMs (paired plus merged/collapsed where applicable), rather than setting a separate target for each component. Run the same genotype and ROH workflow on downsampled data and compare with full-depth results.
3. For both tracks, preserve branch labels, use consistent mapping/base-quality and genotype filters, and report callability/DP alongside ROH. The target depth and primary preprocessing branch remain to be decided from coverage and QC summaries.

### Key outputs

- Baseline ROH: `qc/roh/hardcall_baseline/20261116_222813/`
- Branch comparison and discordance diagnostics: `qc/roh/fastp_merge_exploration/20261121_123041/`
- DP/MAF sensitivity: `qc/roh/dp_maf_sensitivity/`
- Initial PLINK grid: `qc/roh/plink_parameter_grid/20261122_230034_13044773/`
- Extended factorial grid: `qc/roh/plink_parameter_grid_extended/20261123_103857_13048825/`



### Date: 11/25/2026 — Public elephant BAM depth assessment and downsampling plan (26 November 2026)

**Summary** The public Pečnerová-track BAM set has been prepared at full depth with duplicate reads removed. The completed set contains 70 BAMs for 14 samples across the available preprocessing branches and read types. These files remain on the Quartz project storage; they are not part of this GitHub repository.

### Result
Autosomal coverage was summarized separately by branch and read type, excluding duplicate reads and requiring mapping quality 20. Median mean depth (×) was:
| Branch | Read type | Zambia median depth (×) | Public median depth (×) | Public samples at or above Zambia median |
|---|---|---:|---:|---:|
| AdapterRemoval | collapsed | 2.302 | 3.478 | 11/14 |
| AdapterRemoval | paired | 6.846 | 21.840 | 8/14 |
| current fastp | paired | 10.075 | 25.948 | 12/14 |
| fastp merge | merged | 1.675 | 2.058 | 8/14 |
| fastp merge | paired | 7.446 | 22.729 | 8/14 |


### Next Steps：
For the matched-depth sensitivity analysis, the plan is to downsample each read-type stratum to its corresponding Zambia median, using only public samples whose observed depth meets that target. The four samples eligible across all five strata are KR0027, KR0068, KR0138, and QE2798. The full-depth public analysis remains the primary result; this four-sample matched-depth set is a sensitivity analysis. Downsampling has not yet been run.

After downsampling, verify achieved depth and file integrity, then call genotypes and run ROH using the same settings as the full-depth comparison. Keep branch/read-type strata separate; do not combine paired, merged, and collapsed reads when estimating target depth.
Transfer status

The full-depth duplicate-removed BAMs are present on Quartz storage. Transfer to the shared Slate project directory is pending confirmation of the destination path. Do not place BAMs in GitHub. After transfer, compare source and destination file counts and checksums.

### Date: 11/26/2026 — Public elephant dedup-BAM file uploaded to Slate!
/N/project/ZambianElephants/public_roh/full_depth/deduplicated/pecnerova/


### Date: 12/03/2026 — LoxAfr4 reference uploaded

Copied the LoxAfr4 reference FASTA and FASTA index to the shared Slate project space so the collaborator can run ANGSD analyses without accessing Quartz scratch storage.

- Files: `LoxAfr4.fa`, `LoxAfr4.fa.fai`
- Slate location: `/N/project/ZambianElephants/reference/LoxAfr4/`
- Transfer verification: SHA-256 checksums passed for both files.

### Date: 12/03/2026 — Joint BAM files uploaded to Slate

- Slate location: `/N/project/ZambianElephants/roh/joint_bams/20261130_111433`
- Transfer verification: all 44 BAM files and 44 index files passed SHA-256 verification.

### Date: 12/04/2026 — Downsampled BAM files

Five public samples were downsampled to a target depth of 9.25×. The available record does not confirm that the downsampled BAMs and indexes were uploaded to Slate or checksum-verified.

### Date: 12/04/2026 — Joint-BAM ROH and downsample coverage results

The full-depth joint hard-call ROH sensitivity analysis completed for the AdapterRemoval paired+collapsed and fastp_merge paired+merged branches (22 samples per branch: 14 public and 8 Zambia). The 20 branch-by-scenario runs and aggregation completed. Results and workflow scripts are archived under `results/roh/joint_bam_hardcall/20261203_090748/` and `scripts/joint_bam_roh/`.

Five public samples were downsampled to a target of 9.25×. Achieved mean depth was 9.2485–9.2505×, and 1× breadth ranged from 94.53% to 95.05%. Per-sample TSVs and coverage scripts are archived under `results/roh/joint_bam_downsample/five_samples_retry_20261203_225902/` and `scripts/joint_bam_downsampling/`.

Downsample ROH was still pending as of this update and is not included as a completed result.

### Date: 12/05/2026 — Downsampled joint-BAM ROH comparison completed

Five selected public elephants were downsampled to a target mean depth of 9.25x and analyzed in the AdapterRemoval paired+collapsed and fastp_merge paired+merged branches. ROH was called from joint hard genotypes using the same baseline PLINK settings as the full-depth comparison. Across the five matched samples, mean FROH was 0.338183% downsampled versus 0.353727% full-depth for AdapterRemoval (mean change -0.015544 percentage points), and 0.395665% versus 0.413178% for fastp_merge (mean change -0.017513 percentage points). These values describe the selected five-sample subset, not all public elephants.


### Date 12/05/2026 -- ROH related results summary
Number of Segments/Kb/FROH%
**GL-informed + full-depth + 14 public elephants**
### | Sample | AdapterRemoval | fastp_merge |
|---|---:|---:|
| DS1506 | 1 / 1,483.05 / 0.055677 | 4 / 4,622.79 / 0.173549 |
| DS1507 | 2 / 2,707.34 / 0.101639 | 0 / 0 / 0 |
| KR0027 | 66 / 92,986.10 / 3.490881 | 66 / 98,756.70 / 3.707521 |
| KR0068 | 110 / 191,411.00 / 7.185945 | 113 / 214,774.00 / 8.063038 |
| KR0116 | 120 / 197,512.00 / 7.414989 | 122 / 221,938.00 / 8.331989 |
| KR0138 | 62 / 96,553.60 / 3.624812 | 68 / 111,719.00 / 4.194151 |
| LO3503 | 9 / 11,689.90 / 0.438862 | 11 / 16,016.30 / 0.601283 |
| LO3505 | 3 / 3,840.17 / 0.144168 | 11 / 14,402.20 / 0.540687 |
| NA5205 | 54 / 74,218.70 / 2.786316 | 67 / 95,982.70 / 3.603379 |
| NA5206 | 30 / 39,804.90 / 1.494354 | 53 / 68,300.90 / 2.564150 |
| NA5207 | 145 / 218,413.00 / 8.199653 | 148 / 241,361.00 / 9.061166 |
| NA5208 | 57 / 72,671.90 / 2.728246 | 69 / 96,489.70 / 3.622413 |
| QE0870 | 13 / 17,519.60 / 0.657720 | 12 / 18,470.10 / 0.693404 |
| QE2798 | 13 / 16,334.20 / 0.613218 | 17 / 23,544.80 / 0.883918 |


**GL-informed + full-depth + 8 Zambian elephants**
| Sample | AdapterRemoval：片段数 / ROH kb / FROH% | fastp_merge：片段数 / ROH kb / FROH% |
|---|---:|---:|
| Zambia01 | 17 / 20,804.10 / 0.781027 | 24 / 29,904.60 / 1.122677 |
| Zambia02 | 21 / 26,140.50 / 0.981366 | 22 / 29,956.10 / 1.124611 |
| Zambia03 | 24 / 32,958.20 / 1.237316 | 44 / 56,533.20 / 2.122367 |
| Zambia04 | 33 / 43,904.60 / 1.648265 | 38 / 53,479.60 / 2.007729 |
| Zambia05 | 23 / 30,791.70 / 1.155981 | 31 / 41,649.40 / 1.563600 |
| Zambia06 | 19 / 21,563.10 / 0.809521 | 22 / 26,488.10 / 0.994415 |
| Zambia07 | 25 / 32,649.50 / 1.225726 | 27 / 36,034.70 / 1.352813 |
| Zambia08 | 14 / 17,873.60 / 0.671010 | 27 / 33,757.10 / 1.267308 |

**Joint-call + downsample + 5 arbitrarily selected public elephants**
| Branch | Sample | Downsample：Segment / kb / FROH% | Full depth：Segment / kb / FROH% |
|---|---|---:|---:|
| AdapterRemoval | DS1506 | 0 / 0 / 0 | 0 / 0 / 0 |
| AdapterRemoval | KR0027 | 10 / 12,872.60 / 0.483263 | 9 / 12,930.80 / 0.485448 |
| AdapterRemoval | LO3503 | 0 / 0 / 0 | 0 / 0 / 0 |
| AdapterRemoval | NA5205 | 19 / 23,390.30 / 0.878118 | 20 / 25,586.20 / 0.960556 |
| AdapterRemoval | QE0870 | 6 / 8,777.79 / 0.329535 | 6 / 8,593.91 / 0.322632 |
| fastp_merge | DS1506 | 0 / 0 / 0 | 0 / 0 / 0 |
| fastp_merge | KR0027 | 11 / 14,863.30 / 0.557997 | 12 / 17,259.20 / 0.647944 |
| fastp_merge | LO3503 | 0 / 0 / 0 | 0 / 0 / 0 |
| fastp_merge | NA5205 | 20 / 26,921.50 / 1.010686 | 22 / 28,908.10 / 1.085267 |
| fastp_merge | QE0870 | 9 / 10,911.60 / 0.409643 | 7 / 8,861.58 / 0.332681 |




**GL-informed full-depth ROH results for public samples comparing Pecnerova's
| Sample | Location | Pečnerová FROH% | Our AdapterRemoval FROH% | Δ pp | Our fastp_merge FROH% | Δ pp |
|---|---|---:|---:|---:|---:|---:|
| DS1506 | Dzanga Sangha | 2.717 | 0.056 | -2.661 | 0.174 | -2.543 |
| DS1507 | Dzanga Sangha | 2.648 | 0.102 | -2.547 | 0.000 | -2.648 |
| KR0027 | Kruger | 12.107 | 3.491 | -8.616 | 3.708 | -8.400 |
| KR0068 | Kruger | 17.491 | 7.186 | -10.305 | 8.063 | -9.428 |
| KR0116 | Kruger | 18.006 | 7.415 | -10.591 | 8.332 | -9.674 |
| KR0138 | Kruger | 14.057 | 3.625 | -10.433 | 4.194 | -9.863 |
| LO3503 | Lope | 2.702 | 0.439 | -2.263 | 0.601 | -2.101 |
| LO3505 | Lope | 3.517 | 0.144 | -3.373 | 0.541 | -2.976 |
| NA5205 | Namib Desert | 18.467 | 2.786 | -15.681 | 3.603 | -14.864 |
| NA5206 | Namib Desert | 16.127 | 1.494 | -14.633 | 2.564 | -13.563 |
| NA5207 | Namib Desert | 26.919 | 8.200 | -18.719 | 9.061 | -17.858 |
| NA5208 | Namib Desert | 15.331 | 2.728 | -12.603 | 3.622 | -11.708 |
| QE0870 | QENP Mweya | 6.537 | 0.658 | -5.880 | 0.693 | -5.844 |
| QE2798 | QENP Ishasha | 7.249 | 0.613 | -6.636 | 0.884 | -6.365 |

### Date: 12/05/2026 — Joint full-depth GL-informed ROH sensitivity

A 20-report PLINK sensitivity analysis was completed on full-depth joint ANGSD/Beagle genotype calls, with 10 one-factor-at-a-time settings for each branch. Baseline mean FROH across 22 samples was 2.156668% for AdapterRemoval and 2.618008% for fastp_merge.

Across the tested settings, mean FROH ranged from 0.281760% to 8.365035% for AdapterRemoval and from 0.536321% to 9.128957% for fastp_merge. Minimum ROH length and tolerated window heterozygosity had the strongest effects. Minimum-SNP and missing-window thresholds did not change the summaries in this dataset. Pečnerová's original initial-QC `-sites` mask was not applied.
