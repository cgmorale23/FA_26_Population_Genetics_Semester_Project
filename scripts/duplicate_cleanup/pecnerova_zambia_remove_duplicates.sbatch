#!/usr/bin/env bash
#SBATCH --job-name=pec_zam_rmdup
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=1-40%4
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/duplicate_cleanup_array/pecnerova_zambia_rmdup_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/duplicate_cleanup_array/pecnerova_zambia_rmdup_%A_%a.err

set -euo pipefail

module purge
module load gnu/14.2.0
module load samtools/1.17

ROOT="/N/scratch/xta1/ZambiaElephants"
INPUT_ROOT="$ROOT/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova"
OUTPUT_ROOT="$ROOT/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova_zambia_dedup_removed"
BAM_LIST="$ROOT/qc/duplicate/pecnerova_zambia_dupmark_bams.txt"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

if [[ ! -r "$BAM_LIST" ]]; then
    echo "ERROR: missing BAM list: $BAM_LIST" >&2
    exit 2
fi

BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$BAM_LIST")
if [[ -z "${BAM:-}" || ! -s "$BAM" ]]; then
    echo "ERROR: missing or empty BAM for array task ${SLURM_ARRAY_TASK_ID}: $BAM" >&2
    exit 2
fi

case "$BAM" in
    "$INPUT_ROOT"/*) ;;
    *)
        echo "ERROR: BAM is outside the expected Pečnerová output root: $BAM" >&2
        exit 2
        ;;
esac

if [[ ! -s "$BAM.bai" ]]; then
    echo "ERROR: missing BAM index: $BAM.bai" >&2
    exit 2
fi

REL="${BAM#"$INPUT_ROOT"/}"
REL_OUT="${REL%.dupmark.bam}.dedup.bam"
OUT="$OUTPUT_ROOT/$REL_OUT"
OUT_DIR=$(dirname "$OUT")
TMP="${OUT%.bam}.partial.${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.bam"
TMP_SUMMARY="$TMP.summary.txt"

mkdir -p "$OUT_DIR"

if [[ -e "$OUT" || -e "$OUT.bai" || -e "$OUT.summary.txt" ]]; then
    echo "ERROR: output already exists; refusing to overwrite: $OUT" >&2
    exit 3
fi

trap 'rm -f -- "$TMP" "$TMP.bai" "$TMP_SUMMARY"' EXIT

echo "Job ID: $SLURM_JOB_ID"
echo "Array task: $SLURM_ARRAY_TASK_ID"
echo "Input BAM: $BAM"
echo "Output BAM: $OUT"
echo "Samtools: $(samtools --version | head -n 1)"

samtools quickcheck -v "$BAM"

RECORDS_BEFORE=$(samtools view -c "$BAM")
DUPLICATE_RECORDS=$(samtools view -c -f 0x400 "$BAM")

samtools view -@ "$THREADS" -b -F 0x400 -o "$TMP" "$BAM"
samtools quickcheck -v "$TMP"
samtools index -@ "$THREADS" "$TMP"

RECORDS_AFTER=$(samtools view -c "$TMP")
DUPLICATES_REMAINING=$(samtools view -c -f 0x400 "$TMP")
EXPECTED_AFTER=$((RECORDS_BEFORE - DUPLICATE_RECORDS))

if [[ "$RECORDS_AFTER" -ne "$EXPECTED_AFTER" ]]; then
    echo "ERROR: record count mismatch: expected $EXPECTED_AFTER, observed $RECORDS_AFTER" >&2
    exit 4
fi

if [[ "$DUPLICATES_REMAINING" -ne 0 ]]; then
    echo "ERROR: duplicate-flagged records remain: $DUPLICATES_REMAINING" >&2
    exit 4
fi

{
    printf 'input_bam\t%s\n' "$BAM"
    printf 'output_bam\t%s\n' "$OUT"
    printf 'records_before\t%s\n' "$RECORDS_BEFORE"
    printf 'duplicate_records_removed\t%s\n' "$DUPLICATE_RECORDS"
    printf 'records_after\t%s\n' "$RECORDS_AFTER"
    printf 'duplicate_flagged_records_remaining\t%s\n' "$DUPLICATES_REMAINING"
    printf 'method\tsamtools view -F 0x400\n'
} > "$TMP_SUMMARY"

mv -- "$TMP" "$OUT"
mv -- "$TMP.bai" "$OUT.bai"
mv -- "$TMP_SUMMARY" "$OUT.summary.txt"
trap - EXIT

echo "Completed: $OUT"
echo "Removed duplicate-flagged records: $DUPLICATE_RECORDS"

