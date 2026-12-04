# Downsample five public joint BAMs to the Zambia median depth

This workflow uses a common target of 9.25x for both branches and five public samples, one per sample-ID prefix: DS1506, KR0027, LO3503, NA5205, and QE0870. The selection is an operational example based on the IDs and coverage table; confirm that the prefixes correspond to the intended geographic regions using the project sample metadata before interpreting them as regional representatives.

The script calculates a sample- and branch-specific fraction (`9.25 / observed mean depth`) and subsamples each whole joint BAM once. It creates 10 jobs total. It verifies that every selected BAM is above the target in both branches before submitting. The Zambia BAMs remain full depth.

Copy this directory to:

```text
/N/scratch/xta1/ZambiaElephants/slurm/scripts/joint_bam_downsampling_5samples/
```

Then submit from Quartz:

```bash
ROOT="/N/scratch/xta1/ZambiaElephants"
bash "$ROOT/slurm/scripts/joint_bam_downsampling_5samples/submit_five_joint_bams.sh"
```

The submitter reads the current `joint_bam_depth/LATEST_RUN`. It prints the observed depth and fraction for each sample/branch and writes the run path to `joint_bam_downsample/LATEST_FIVE_SAMPLES_RUN`.

Check completion:

```bash
RUN=$(cat "$ROOT/qc/roh/joint_bam_downsample/LATEST_FIVE_SAMPLES_RUN")
find "$RUN/actual_depth" -type f -name '*.tsv' -size +0c | wc -l
```

Expect 10 nonempty actual-depth files. Each reports achieved depth after sampling. This workflow does not call genotypes or calculate ROH; those are subsequent steps.
