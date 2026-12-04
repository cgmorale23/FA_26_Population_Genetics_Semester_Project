#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
JOINT_BASE="${JOINT_BASE:-$ROOT/qc/roh/imputation_22/20261130_111433/joint_bams}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_downsampling}"
RUN="${RUN:-$ROOT/qc/roh/joint_bam_depth/$(date +%Y%m%d_%H%M%S)}"
PUBLIC=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
BRANCHES=(adapterremoval fastp_merge)

[[ -r "$SCRIPT_DIR/joint_bam_depth_array.sbatch" ]] || { echo "Missing array script: $SCRIPT_DIR/joint_bam_depth_array.sbatch" >&2; exit 2; }
mkdir -p "$RUN/tasks" "$ROOT/slurm/logs/joint_bam_downsampling" "$ROOT/qc/roh/joint_bam_depth"
: > "$RUN/bam_manifest.tsv"

for branch in "${BRANCHES[@]}"; do
  dir="$JOINT_BASE/$branch"
  [[ -d "$dir" ]] || { echo "Missing branch directory: $dir" >&2; exit 2; }
  for sample in "${PUBLIC[@]}" "${ZAMBIA[@]}"; do
    matches=()
    while IFS= read -r bam; do matches+=("$bam"); done < <(find "$dir" -maxdepth 1 -type f -name "${sample}*.bam" -print | sort)
    ((${#matches[@]}==1)) || { echo "Expected one joint BAM for $branch/$sample; found ${#matches[@]}" >&2; exit 2; }
    bam=${matches[0]}
    [[ -s "$bam" && ( -s "$bam.bai" || -s "${bam%.bam}.bai" || -s "$bam.csi" ) ]] || { echo "BAM/index missing: $bam" >&2; exit 2; }
    cohort=public
    [[ "$sample" == Zambia* ]] && cohort=zambia
    printf '%s\t%s\t%s\t%s\n' "$branch" "$sample" "$cohort" "$bam" >> "$RUN/bam_manifest.tsv"
  done
done

n=$(wc -l < "$RUN/bam_manifest.tsv")
[[ "$n" -eq 44 ]] || { echo "Expected 44 joint BAMs; found $n" >&2; exit 2; }
printf '%s\n' "$RUN" > "$ROOT/qc/roh/joint_bam_depth/LATEST_RUN"
job=$(sbatch --parsable --array="1-${n}%8" --export=ALL,JOINT_DEPTH_RUN="$RUN" "$SCRIPT_DIR/joint_bam_depth_array.sbatch")
job=${job%%;*}
echo "Run: $RUN"
echo "Coverage array: $job (44 tasks; 22 samples x 2 combined-read branches)"
echo "When complete, aggregate and inspect: $RUN/tasks/task_*.tsv"
