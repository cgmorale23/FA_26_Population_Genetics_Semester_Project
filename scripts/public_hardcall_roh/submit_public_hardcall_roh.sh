#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts}"
BAM_ROOT="${BAM_ROOT:-$ROOT/mapping/sensitivity/public_roh/full_depth/deduplicated/pecnerova}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="${RUN_DIR:-$ROOT/qc/roh/public_hardcall_full_depth/$RUN_ID}"
LOG_DIR="$ROOT/slurm/logs/public_hardcall"
CALL_SCRIPT="$SCRIPT_DIR/public_hardcall_call_array.sbatch"
FINAL_SCRIPT="$SCRIPT_DIR/public_hardcall_finalize.sbatch"

samples=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
strata=(
  "adapterremoval paired"
  "adapterremoval collapsed"
  "current_fastp paired"
  "fastp_merge merged"
  "fastp_merge paired"
)

for file in "$CALL_SCRIPT" "$FINAL_SCRIPT" "$REF" "$REF.fai"; do
    if [[ ! -r "$file" ]]; then
        echo "ERROR: required file missing or unreadable: $file" >&2
        exit 2
    fi
done
if [[ -e "$RUN_DIR" ]]; then
    echo "ERROR: run directory already exists; refusing to overwrite: $RUN_DIR" >&2
    exit 3
fi

for stratum in "${strata[@]}"; do
    read -r branch read_type <<< "$stratum"
    for sample in "${samples[@]}"; do
        bam="$BAM_ROOT/$branch/$sample/${sample}.${read_type}.Library1.dedup.bam"
        if [[ ! -s "$bam" || ! -s "$bam.bai" ]]; then
            echo "ERROR: missing public dedup BAM or index: $bam" >&2
            exit 2
        fi
    done
done

mkdir -p "$RUN_DIR" "$LOG_DIR"
printf '%s\n' "${samples[@]}" > "$RUN_DIR/public_samples.txt"
printf 'Run directory: %s\n' "$RUN_DIR"
printf 'BAM root: %s\nReference: %s\n' "$BAM_ROOT" "$REF"
printf 'Samples: %d; strata: %d; chromosome calling tasks: 135\n' "${#samples[@]}" "${#strata[@]}"

CALL_JOB=$(sbatch --parsable \
  --export=ALL,ROOT="$ROOT",BAM_ROOT="$BAM_ROOT",REF="$REF",RUN_DIR="$RUN_DIR",SAMPLES_FILE="$RUN_DIR/public_samples.txt" \
  "$CALL_SCRIPT")
CALL_JOB="${CALL_JOB%%;*}"
echo "Submitted chromosome genotype calling array: $CALL_JOB"

FINAL_JOB=$(sbatch --parsable \
  --dependency="afterok:$CALL_JOB" \
  --export=ALL,ROOT="$ROOT",RUN_DIR="$RUN_DIR",SAMPLES_FILE="$RUN_DIR/public_samples.txt" \
  "$FINAL_SCRIPT")
FINAL_JOB="${FINAL_JOB%%;*}"
echo "Submitted dependent merge/PLINK ROH job: $FINAL_JOB"
echo "The ROH job starts only after all 135 calling tasks succeed."
echo "Monitor with: squeue -j $CALL_JOB,$FINAL_JOB"
echo "Results will be under: $RUN_DIR"
