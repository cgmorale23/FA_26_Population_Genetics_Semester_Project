#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
SCRIPT_DIR="$ROOT/slurm/scripts"
BAM_ROOT="$ROOT/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova_zambia_dedup_removed"
REF="$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa"
RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$ROOT/qc/genotypes/zambia_preprocessing_control/fastp_merge_paired_only/$RUN_ID"
LOG_DIR="$ROOT/slurm/logs"

ARRAY_SCRIPT="$SCRIPT_DIR/genotype_fastp_merge_paired_only_array.sbatch"
POST_SCRIPT="$SCRIPT_DIR/genotype_fastp_merge_paired_only_post.sbatch"

for sample_number in {1..8}; do
    sample="Zambia$(printf '%02d' "$sample_number")"
    bam="$BAM_ROOT/fastp_merge/dup_cleanup/${sample}.paired.Library1.dedup.bam"

    if [[ ! -s "$bam" || ! -s "$bam.bai" ]]; then
        echo "ERROR: missing BAM or index: $bam" >&2
        exit 2
    fi
done

mkdir -p "$RUN_DIR" "$LOG_DIR"
chmod +x "$ARRAY_SCRIPT" "$POST_SCRIPT"

ARRAY_JOB=$(sbatch --parsable \
    --export=ALL,ROOT="$ROOT",BAM_ROOT="$BAM_ROOT",REF="$REF",RUN_DIR="$RUN_DIR" \
    "$ARRAY_SCRIPT")
ARRAY_JOB="${ARRAY_JOB%%;*}"

POST_JOB=$(sbatch --parsable \
    --dependency="afterok:$ARRAY_JOB" \
    --export=ALL,ROOT="$ROOT",REF="$REF",RUN_DIR="$RUN_DIR" \
    "$POST_SCRIPT")
POST_JOB="${POST_JOB%%;*}"

printf 'Run ID: %s\nRun directory: %s\n' "$RUN_ID" "$RUN_DIR"
printf 'Genotype array job: %s (27 chromosomes; concurrency 6)\n' "$ARRAY_JOB"
printf 'Aggregation and ROH job: %s (after array success)\n' "$POST_JOB"
