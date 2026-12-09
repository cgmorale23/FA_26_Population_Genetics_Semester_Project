#!/usr/bin/env bash
#SBATCH --job-name=fullbam_cov
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=1-1%20
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/full_bam_depth_breadth_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/full_bam_depth_breadth_%A_%a.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
MANIFEST="${MANIFEST:-${ROOT}/qc/duplicate/all_unit_bams.txt}"
SCRIPT="${ROOT}/slurm/scripts/full_bam_depth_breadth_array.py"
OUTDIR="${OUTDIR:-${ROOT}/qc/mapping/post_alignment/full_genome_depth_breadth/run_default}"

module purge
module load gnu/14.2.0
module load python/3.12.4
module load samtools/1.17

if [[ ! -r "$MANIFEST" ]]; then
    echo "ERROR: missing BAM inventory: $MANIFEST" >&2
    exit 2
fi
if [[ ! -r "$SCRIPT" ]]; then
    echo "ERROR: missing Python worker: $SCRIPT" >&2
    exit 2
fi
if ! command -v samtools >/dev/null 2>&1; then
    echo "ERROR: samtools is unavailable after loading samtools/1.17" >&2
    exit 127
fi

echo "Job ID: ${SLURM_JOB_ID:-local}"
echo "Array task: ${SLURM_ARRAY_TASK_ID:-unset}"
echo "Host: $(hostname)"
echo "Python: $(python3 --version 2>&1)"
echo "Samtools: $(samtools --version | head -n 1)"
echo "Manifest: $MANIFEST"
echo "Output directory: $OUTDIR"

python3 "$SCRIPT" \
    --root "$ROOT" \
    --manifest "$MANIFEST" \
    --outdir "$OUTDIR" \
    --task-id "$SLURM_ARRAY_TASK_ID"
