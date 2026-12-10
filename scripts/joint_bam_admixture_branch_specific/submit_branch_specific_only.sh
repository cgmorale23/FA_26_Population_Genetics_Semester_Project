#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
CALL_RUN="${1:-$(cat "$ROOT/qc/roh/joint_bam_hardcall/LATEST_RUN") }"
CALL_RUN="$(printf '%s' "$CALL_RUN" | sed 's/[[:space:]]*$//')"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_admixture_branch_specific}"
OUT_RUN="${JOINT_BRANCH_RUN:-$ROOT/qc/popgen/joint_bam_admixture_branch_specific/$(date +%Y%m%d_%H%M%S)}"

[[ -r "$SCRIPT_DIR/branch_specific_only.sbatch" ]] || { echo "Missing sbatch script: $SCRIPT_DIR/branch_specific_only.sbatch" >&2; exit 2; }
[[ -d "$CALL_RUN/calls" ]] || { echo "Missing calls directory: $CALL_RUN/calls" >&2; exit 2; }
for branch in adapterremoval fastp_merge; do
  for chr in $(seq 1 27); do
    bcf="$CALL_RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
    [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing full-depth call BCF/index: $bcf" >&2; exit 2; }
  done
done

mkdir -p "$OUT_RUN" "$ROOT/slurm/logs/joint_bam_admixture_branch_specific" \
  "$ROOT/qc/popgen/joint_bam_admixture_branch_specific"
printf '%s\n' "$OUT_RUN" > "$ROOT/qc/popgen/joint_bam_admixture_branch_specific/LATEST_RUN"
job=$(sbatch --parsable --array=1-2%2 \
  --export=ALL,JOINT_CALL_RUN="$CALL_RUN",JOINT_BRANCH_RUN="$OUT_RUN" \
  "$SCRIPT_DIR/branch_specific_only.sbatch")
job=${job%%;*}
echo "Full-depth joint-call source: $CALL_RUN"
echo "Branch-specific output: $OUT_RUN"
echo "Array job: $job (1=AdapterRemoval, 2=fastp_merge)"
