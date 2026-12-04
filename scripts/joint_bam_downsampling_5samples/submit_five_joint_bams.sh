#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
DEPTH_RUN="${1:-$(cat "$ROOT/qc/roh/joint_bam_depth/LATEST_RUN")}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_downsampling_5samples}"
TARGET="${TARGET:-9.25}"
DS_RUN="${DS_RUN:-$ROOT/qc/roh/joint_bam_downsample/five_samples_$(date +%Y%m%d_%H%M%S)}"
DEPTH_TSV="$DEPTH_RUN/joint_bam_depth_by_sample.tsv"
ARRAY_SCRIPT="$SCRIPT_DIR/five_joint_bam_downsample.sbatch"

SAMPLES=(DS1506 KR0027 LO3503 NA5205 QE0870)
BRANCHES=(adapterremoval fastp_merge)

[[ -s "$DEPTH_TSV" ]] || { echo "Missing depth table: $DEPTH_TSV" >&2; exit 2; }
[[ -r "$ARRAY_SCRIPT" ]] || { echo "Missing array script: $ARRAY_SCRIPT" >&2; exit 2; }
awk -v t="$TARGET" 'BEGIN {exit !(t>0)}' || { echo "Invalid target: $TARGET" >&2; exit 2; }

mkdir -p "$DS_RUN/tasks" "$DS_RUN/actual_depth" "$ROOT/slurm/logs/joint_bam_downsampling_5samples"
MANIFEST="$DS_RUN/downsample_manifest.tsv"

python3 - "$DEPTH_TSV" "$MANIFEST" "$TARGET" <<'PY'
import csv, sys
depth_path, manifest_path, target_s = sys.argv[1:]
target = float(target_s)
samples = ("DS1506", "KR0027", "LO3503", "NA5205", "QE0870")
branches = ("adapterremoval", "fastp_merge")
with open(depth_path, newline="") as src:
    rows = {(r["branch"], r["sample"]): r for r in csv.DictReader(src, delimiter="\t")}
selected = []
for sample in samples:
    for branch in branches:
        row = rows.get((branch, sample))
        if row is None or row["cohort"] != "public":
            raise SystemExit(f"Missing public depth row: {branch}/{sample}")
        observed = float(row["mean_depth_x"])
        if observed <= target:
            raise SystemExit(f"{branch}/{sample} has {observed:.4f}x, not above target {target:.4f}x")
        selected.append((branch, sample, row["bam"], observed, target, target / observed))
with open(manifest_path, "w") as out:
    for branch, sample, bam, observed, target, fraction in selected:
        out.write(f"{branch}\t{sample}\t{bam}\t{observed:.8f}\t{target:.8f}\t{fraction:.10f}\n")
print("Selected public samples:", ", ".join(samples))
print(f"Target depth: {target:.2f}x; jobs: {len(selected)}")
for branch, sample, _, observed, _, fraction in selected:
    print(f"{branch}\t{sample}\t{observed:.3f}x\tfraction={fraction:.4f}")
PY

printf '%s\n' "$DS_RUN" > "$ROOT/qc/roh/joint_bam_downsample/LATEST_FIVE_SAMPLES_RUN"
job=$(sbatch --parsable --array="1-10%5" --export=ALL,JOINT_DS_RUN="$DS_RUN" \
  "$ARRAY_SCRIPT")
job=${job%%;*}
echo "Downsample run: $DS_RUN"
echo "Array job: $job (10 tasks; 5 samples x 2 branches)"
