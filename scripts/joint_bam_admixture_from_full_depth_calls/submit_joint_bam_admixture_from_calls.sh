#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
if (($# > 1)); then echo "Usage: $0 [FULL_DEPTH_JOINT_CALL_RUN]" >&2; exit 2; fi
if (($# == 1)); then
  CALL_RUN="$1"
else
  CALL_RUN=$(cat "$ROOT/qc/roh/joint_bam_hardcall/LATEST_RUN")
fi
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_admixture_from_full_depth_calls}"
OUT_RUN="${OUT_RUN:-$ROOT/qc/popgen/joint_bam_admixture_full_depth/$(date +%Y%m%d_%H%M%S)}"

[[ -r "$SCRIPT_DIR/joint_bam_admixture_from_calls.sbatch" ]] || { echo "Missing finalizer: $SCRIPT_DIR/joint_bam_admixture_from_calls.sbatch" >&2; exit 2; }
[[ -d "$CALL_RUN/calls" ]] || { echo "Missing calls directory: $CALL_RUN/calls" >&2; exit 2; }
for branch in adapterremoval fastp_merge; do
  for chr in $(seq 1 27); do
    bcf="$CALL_RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
    [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing full-depth call BCF/index: $bcf" >&2; exit 2; }
  done
done

mkdir -p "$OUT_RUN" "$ROOT/slurm/logs/joint_bam_admixture_from_full_depth_calls" \
  "$ROOT/qc/popgen/joint_bam_admixture_full_depth"
printf '%s\n' "$OUT_RUN" > "$ROOT/qc/popgen/joint_bam_admixture_full_depth/LATEST_RUN"
job=$(sbatch --parsable --export=ALL,JOINT_CALL_RUN="$CALL_RUN",JOINT_POPGEN_RUN="$OUT_RUN" \
  "$SCRIPT_DIR/joint_bam_admixture_from_calls.sbatch")
job=${job%%;*}
echo "Full-depth joint-call source: $CALL_RUN"
echo "ADMIXTURE/PCA input run: $OUT_RUN"
echo "Finalization job: $job"
