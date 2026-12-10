#!/usr/bin/env bash
#SBATCH --job-name=pec_zam_dedup_qc
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00

set -euo pipefail

module purge
module load gnu/14.2.0
module load python/3.12.4
module load samtools/1.17

ROOT="${ROOT:?ROOT is required}"
DEDUP_ROOT="${DEDUP_ROOT:?DEDUP_ROOT is required}"
BAM_LIST="${BAM_LIST:?BAM_LIST is required}"
TASK_DIR="${TASK_DIR:?TASK_DIR is required}"
WORKER="${WORKER:?WORKER is required}"

echo "Job ID: ${SLURM_JOB_ID:-local}"
echo "Array task: ${SLURM_ARRAY_TASK_ID:-unset}"
echo "Host: $(hostname)"
echo "Python: $(python3 --version 2>&1)"
echo "Samtools: $(samtools --version | head -n 1)"
echo "BAM list: $BAM_LIST"
echo "Final BAM root: $DEDUP_ROOT"

python3 -u "$WORKER" task \
    --bam-list "$BAM_LIST" \
    --dedup-root "$DEDUP_ROOT" \
    --task-dir "$TASK_DIR" \
    --task-id "$SLURM_ARRAY_TASK_ID" \
    --samtools samtools
