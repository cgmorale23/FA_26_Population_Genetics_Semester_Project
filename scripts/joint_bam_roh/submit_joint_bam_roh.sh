#!/usr/bin/env bash
set -euo pipefail

# Submit joint-BAM hard-call ROH workflow for two available combined-read branches.
# Run this on Quartz after loading a compatible samtools module.

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
JOINT_BASE="${JOINT_BASE:-$ROOT/qc/roh/imputation_22/20261130_111433/joint_bams}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_roh}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
RUN="${RUN:-$ROOT/qc/roh/joint_bam_hardcall/$(date +%Y%m%d_%H%M%S)}"

PUBLIC=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
BRANCHES=(adapterremoval fastp_merge)

for f in "$SCRIPT_DIR/joint_bam_roh_call_array.sbatch" \
         "$SCRIPT_DIR/joint_bam_roh_prepare.sbatch" \
         "$SCRIPT_DIR/joint_bam_roh_sensitivity_array.sbatch" \
         "$SCRIPT_DIR/joint_bam_roh_aggregate.sbatch"; do
  [[ -r "$f" ]] || { echo "Missing workflow script: $f" >&2; exit 2; }
done
[[ -s "$REF" ]] || { echo "Missing reference FASTA: $REF" >&2; exit 2; }
[[ -d "$JOINT_BASE" ]] || { echo "Missing joint BAM root: $JOINT_BASE" >&2; exit 2; }

mkdir -p "$RUN" "$RUN/lists" "$RUN/metadata" "$RUN/calls" "$RUN/logs" "$ROOT/slurm/logs/joint_bam_roh"
printf '%s\n' "$RUN" > "$ROOT/qc/roh/joint_bam_hardcall/LATEST_RUN"
printf 'branch\tsample\tcohort\tbam\n' > "$RUN/metadata/joint_bam_manifest.tsv"

for branch in "${BRANCHES[@]}"; do
  dir="$JOINT_BASE/$branch"
  [[ -d "$dir" ]] || { echo "Missing joint BAM branch directory: $dir" >&2; exit 2; }
  : > "$RUN/lists/${branch}.bamlist"
  : > "$RUN/metadata/${branch}.samples.txt"
  for sample in "${PUBLIC[@]}" "${ZAMBIA[@]}"; do
    matches=()
    while IFS= read -r path; do matches+=("$path"); done < <(
      find "$dir" -type f -name "${sample}*.bam" -print | sort
    )
    if ((${#matches[@]} != 1)); then
      echo "Expected exactly one joint BAM for $branch/$sample; found ${#matches[@]} under $dir" >&2
      printf '  %s\n' "${matches[@]:-}" >&2
      exit 2
    fi
    bam="${matches[0]}"
    [[ -s "$bam" ]] || { echo "Empty BAM: $bam" >&2; exit 2; }
    if [[ ! -s "$bam.bai" && ! -s "${bam%.bam}.bai" && ! -s "$bam.csi" ]]; then
      echo "Missing BAM index for $bam" >&2; exit 2
    fi
    printf '%s\n' "$bam" >> "$RUN/lists/${branch}.bamlist"
    printf '%s\n' "$sample" >> "$RUN/metadata/${branch}.samples.txt"
    cohort=public
    [[ "$sample" == Zambia* ]] && cohort=zambia
    printf '%s\t%s\t%s\t%s\n' "$branch" "$sample" "$cohort" "$bam" >> "$RUN/metadata/joint_bam_manifest.tsv"
  done
  [[ $(wc -l < "$RUN/lists/${branch}.bamlist") -eq 22 ]] || { echo "Expected 22 BAMs for $branch" >&2; exit 2; }
done

export ROOT RUN REF
CALL_JOB=$(sbatch --parsable --array=1-54%18 --export=ALL,JOINT_ROH_RUN="$RUN",JOINT_ROH_REF="$REF" \
  "$SCRIPT_DIR/joint_bam_roh_call_array.sbatch")
CALL_JOB=${CALL_JOB%%;*}
PREP_JOB=$(sbatch --parsable --dependency="afterok:$CALL_JOB" --export=ALL,JOINT_ROH_RUN="$RUN" \
  "$SCRIPT_DIR/joint_bam_roh_prepare.sbatch")
PREP_JOB=${PREP_JOB%%;*}

echo "Run directory: $RUN"
echo "Call array job: $CALL_JOB (2 branches x 27 autosomes)"
echo "Prepare/grid submission job: $PREP_JOB (starts after all calls succeed)"
echo "Monitor: squeue -u \$USER"
