#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN_ID="$(date +%Y%m%d_%H%M%S)"
RUN="$ROOT/qc/roh/joint_bam_angsd_beagle_plink/$RUN_ID"
JOINT="$ROOT/qc/roh/imputation_22/20261130_111433/joint_bams"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_angsd_beagle_roh}"
ARRAY_SCRIPT="$SCRIPT_DIR/angsd_beagle_plink_full_depth_array.sbatch"
FINAL_SCRIPT="$SCRIPT_DIR/angsd_beagle_plink_full_depth_finalize.sbatch"

PUBLIC=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
BRANCHES=(adapterremoval fastp_merge)

[[ -s "$ARRAY_SCRIPT" && -s "$FINAL_SCRIPT" ]] || {
  echo "Missing scripts in $SCRIPT_DIR; copy the supplied .sbatch files there first." >&2
  exit 2
}
mkdir -p "$RUN/lists" "$ROOT/slurm/logs/joint_angsd_beagle_roh"

for branch in "${BRANCHES[@]}"; do
  bamlist="$RUN/lists/${branch}.bamlist"
  : > "$bamlist"
  for sample in "${PUBLIC[@]}" "${ZAMBIA[@]}"; do
    if [[ "$branch" == adapterremoval ]]; then
      bam="$JOINT/$branch/${sample}.paired_plus_collapsed.dedup.bam"
    else
      bam="$JOINT/$branch/${sample}.paired_plus_merged.dedup.bam"
    fi
    [[ -s "$bam" && -s "$bam.bai" ]] || { echo "Missing BAM/index: $bam" >&2; exit 2; }
    printf '%s\n' "$bam" >> "$bamlist"
  done
  [[ "$(wc -l < "$bamlist")" -eq 22 ]] || { echo "Expected 22 BAMs for $branch" >&2; exit 2; }
done

printf '%s\n' "$RUN" > "$ROOT/qc/roh/joint_bam_angsd_beagle_plink/LATEST_RUN"
echo "RUN=$RUN"
echo "Submitting 54 tasks (2 branches x 27 autosomes), max 6 running."
ARRAY_JOB=$(sbatch --parsable --export=ALL,ROOT="$ROOT",GLROH_RUN="$RUN" "$ARRAY_SCRIPT")
ARRAY_JOB=${ARRAY_JOB%%;*}
echo "ANGSD/Beagle array job: $ARRAY_JOB"
FINAL_JOB=$(sbatch --parsable --dependency="afterok:$ARRAY_JOB" --export=ALL,ROOT="$ROOT",GLROH_RUN="$RUN",SCRIPT_DIR="$SCRIPT_DIR" "$FINAL_SCRIPT")
FINAL_JOB=${FINAL_JOB%%;*}
echo "ROH finalizer job: $FINAL_JOB (dependency afterok:$ARRAY_JOB)"
