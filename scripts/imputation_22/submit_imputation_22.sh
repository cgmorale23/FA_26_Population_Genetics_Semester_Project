#!/usr/bin/env bash
set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
SCRIPT_DIR="${ROOT}/slurm/scripts/imputation_22"
LOG_DIR="${ROOT}/slurm/logs/imputation_22"
mkdir -p "$SCRIPT_DIR" "$LOG_DIR"

for f in imputation_22_array.sbatch imputation_22_finalize.sbatch beagle_to_zambia_tped.py; do
    [[ -s "${SCRIPT_DIR}/${f}" ]] || { echo "Missing ${SCRIPT_DIR}/${f}" >&2; exit 1; }
done

export ROOT
RUN="${ROOT}/qc/roh/imputation_22/$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RUN" "$RUN/lists" "$RUN/angsd" "$RUN/beagle" "$RUN/roh" "$RUN/logs"
printf '%s\n' "$RUN" > "${ROOT}/qc/roh/imputation_22/LATEST_RUN"

PUBLIC_ROOT="${ROOT}/mapping/sensitivity/public_roh/full_depth/deduplicated/pecnerova"
ZAMBIA_ROOT="${ROOT}/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova_zambia_dedup_removed"
PUBLIC_SAMPLES=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA_SAMPLES=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
STRATA=(adapterremoval_paired adapterremoval_collapsed current_fastp_paired fastp_merge_merged fastp_merge_paired)

for stratum in "${STRATA[@]}"; do
    case "$stratum" in
        adapterremoval_paired) branch=adapterremoval; type=paired ;;
        adapterremoval_collapsed) branch=adapterremoval; type=collapsed ;;
        current_fastp_paired) branch=current_fastp; type=paired ;;
        fastp_merge_merged) branch=fastp_merge; type=merged ;;
        fastp_merge_paired) branch=fastp_merge; type=paired ;;
    esac
    list="$RUN/lists/${stratum}.bamlist"
    : > "$list"
    for sample in "${PUBLIC_SAMPLES[@]}"; do
        bam="${PUBLIC_ROOT}/${branch}/${sample}/${sample}.${type}.Library1.dedup.bam"
        [[ -s "$bam" && -s "$bam.bai" ]] || { echo "Missing public BAM/index: $bam" >&2; exit 1; }
        printf '%s\n' "$bam" >> "$list"
    done
    for sample in "${ZAMBIA_SAMPLES[@]}"; do
        bam="${ZAMBIA_ROOT}/${branch}/dup_cleanup/${sample}.${type}.Library1.dedup.bam"
        [[ -s "$bam" && -s "$bam.bai" ]] || { echo "Missing Zambia BAM/index: $bam" >&2; exit 1; }
        printf '%s\n' "$bam" >> "$list"
    done
done

# 5 panels x 27 autosomes. Each task runs ANGSD likelihood calling and Beagle.
export IMP22_RUN="$RUN"
export IMP22_ROOT="$ROOT"
ARRAY_JOB=$(sbatch --parsable --array=1-135%5 \
    --export=ALL,IMP22_RUN,IMP22_ROOT \
    "${SCRIPT_DIR}/imputation_22_array.sbatch")
echo "Submitted ANGSD + Beagle array: $ARRAY_JOB"
FINAL_JOB=$(sbatch --parsable --dependency="afterok:${ARRAY_JOB}" \
    --export=ALL,IMP22_RUN,IMP22_ROOT \
    "${SCRIPT_DIR}/imputation_22_finalize.sbatch")
echo "Submitted Zambia ROH finalizer: $FINAL_JOB (depends on all array tasks succeeding)"
echo "Run directory: $RUN"
