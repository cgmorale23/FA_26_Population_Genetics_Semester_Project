#!/usr/bin/env bash

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
DEDUP_ROOT="$ROOT/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova_zambia_dedup_removed"
WORKER="$ROOT/slurm/scripts/pecnerova_zambia_dedup_qc.py"
SBATCH_SCRIPT="$ROOT/slurm/scripts/pecnerova_zambia_dedup_qc.sbatch"

if [[ ! -d "$DEDUP_ROOT" || ! -r "$WORKER" || ! -r "$SBATCH_SCRIPT" ]]; then
    echo "ERROR: final BAM directory or QC scripts are missing" >&2
    exit 2
fi

RUN_ID="$(date +%Y%m%d_%H%M%S)"
RUN_DIR="$ROOT/qc/duplicate/pecnerova_zambia_dedup_qc/$RUN_ID"
TASK_DIR="$RUN_DIR/tasks"
LOG_DIR="$ROOT/slurm/logs/pecnerova_zambia_dedup_qc/$RUN_ID"
BAM_LIST="$RUN_DIR/dedup_bams.txt"
mkdir -p "$TASK_DIR" "$LOG_DIR"
find "$DEDUP_ROOT" -type f -name '*.dedup.bam' -print | sort > "$BAM_LIST"

python3 - "$DEDUP_ROOT" "$BAM_LIST" <<'PY'
import os
import re
import sys

root, list_path = sys.argv[1:]
paths = [line.strip() for line in open(list_path) if line.strip()]
expected = {("Zambia%02d" % sample, branch, read_type)
            for sample in range(1, 9)
            for branch, read_type in (("adapterremoval", "collapsed"),
                                      ("adapterremoval", "paired"),
                                      ("current_fastp", "paired"),
                                      ("fastp_merge", "merged"),
                                      ("fastp_merge", "paired"))}
observed = set()
if len(paths) != 40:
    raise SystemExit("ERROR: expected 40 final deduplicated BAMs, found %d" % len(paths))
for path in paths:
    if not path.startswith(root + os.sep):
        raise SystemExit("ERROR: BAM outside expected directory: " + path)
    rel = os.path.relpath(path, root)
    branch = rel.split(os.sep, 1)[0]
    match = re.match(r"^(Zambia0[1-8])\.([^.]+)\.Library1\.dedup\.bam$", os.path.basename(path))
    if not match:
        raise SystemExit("ERROR: unexpected BAM basename: " + path)
    sample, read_type = match.groups()
    key = (sample, branch, read_type)
    if key in observed:
        raise SystemExit("ERROR: duplicate sample/branch/read-type key: %r" % (key,))
    observed.add(key)
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise SystemExit("ERROR: missing or empty BAM: " + path)
    if not (os.path.isfile(path + ".bai") and os.path.getsize(path + ".bai") > 0):
        raise SystemExit("ERROR: missing BAM index: " + path + ".bai")
    if not (os.path.isfile(path + ".summary.txt") and os.path.getsize(path + ".summary.txt") > 0):
        raise SystemExit("ERROR: missing removal summary: " + path + ".summary.txt")
if observed != expected:
    raise SystemExit("ERROR: expected group set differs; missing=%r extra=%r" % (sorted(expected-observed), sorted(observed-expected)))
print("Validated exactly 40 final BAMs, indexes, and removal summaries.")
PY

echo "Run ID: $RUN_ID"
echo "BAM list: $BAM_LIST"
echo "Task results: $TASK_DIR"
echo "Logs: $LOG_DIR"

sbatch \
    --array=1-40%2 \
    --account=r01340 \
    --partition=general \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task=2 \
    --mem=8G \
    --time=12:00:00 \
    --output="$LOG_DIR/qc_%A_%a.out" \
    --error="$LOG_DIR/qc_%A_%a.err" \
    --export="ALL,ROOT=$ROOT,DEDUP_ROOT=$DEDUP_ROOT,BAM_LIST=$BAM_LIST,TASK_DIR=$TASK_DIR,WORKER=$WORKER" \
    "$SBATCH_SCRIPT"

echo "After all 40 tasks complete, aggregate with:"
echo "module load gnu/14.2.0 python/3.12.4 samtools/1.17"
echo "python3 $WORKER aggregate --task-dir $TASK_DIR --out-dir $RUN_DIR/results --expected 40"
