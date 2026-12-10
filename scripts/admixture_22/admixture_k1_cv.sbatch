#!/usr/bin/env bash
#SBATCH --job-name=admx22_k1
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-19%10
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/k1_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/k1_%A_%a.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
PREP_RUN="${PREP_RUN:?Set PREP_RUN to the completed joint-BAM hard-call branch-specific run}"
[[ -s "$PREP_RUN/source_full_depth_joint_call_run.txt" ]] || { echo "Missing joint-BAM hard-call provenance" >&2; exit 2; }
OUT="$ROOT/qc/popgen/admixture_22/admixture_k1_cv_${SLURM_ARRAY_JOB_ID}"

module purge
module load gnu/14.2.0

ADMIXTURE_BIN="${ADMIXTURE_BIN:-$(command -v admixture || true)}"
[[ -x "$ADMIXTURE_BIN" ]] || {
  echo "ERROR: ADMIXTURE executable not found; set ADMIXTURE_BIN" >&2
  exit 2
}

branches=(adapterremoval fastp_merge)
branch_idx=$((SLURM_ARRAY_TASK_ID / 10))
rep=$((SLURM_ARRAY_TASK_ID % 10 + 1))
branch="${branches[$branch_idx]}"
seed=$((121000 + branch_idx * 100 + rep))

prefix="$PREP_RUN/plink/${branch}.ldpruned.uniqueid"
for ext in bed bim fam; do
  [[ -s "$prefix.$ext" ]] || {
    echo "Missing input: $prefix.$ext" >&2
    exit 2
  }
done

work="$OUT/$branch/rep${rep}"
mkdir -p "$work"
ln -sf "$prefix.bed" "$work/input.bed"
ln -sf "$prefix.bim" "$work/input.bim"
ln -sf "$prefix.fam" "$work/input.fam"

cd "$work"
"$ADMIXTURE_BIN" --cv=10 -j2 -s "$seed" input.bed 1
echo "DONE branch=$branch K=1 replicate=$rep seed=$seed samples=$(wc -l < input.fam)"
