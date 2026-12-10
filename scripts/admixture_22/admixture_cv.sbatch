#!/usr/bin/env bash
#SBATCH --job-name=admx22_cv
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-99%20
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/admixture_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/admixture_%A_%a.err

set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
INPUT_RUN="${INPUT_RUN:?Set INPUT_RUN to the completed joint-BAM hard-call branch-specific run}"
[[ -s "$INPUT_RUN/source_full_depth_joint_call_run.txt" ]] || { echo "Missing joint-BAM hard-call provenance" >&2; exit 2; }
OUT_RUN="${OUT_RUN:-$ROOT/qc/popgen/admixture_22/admixture_cv_${SLURM_ARRAY_JOB_ID}}"

module purge
module load gnu/14.2.0

ADMIXTURE_BIN="${ADMIXTURE_BIN:-$(command -v admixture || true)}"
if [[ -z "$ADMIXTURE_BIN" || ! -x "$ADMIXTURE_BIN" ]]; then
  echo "ERROR: admixture executable not found. Load its Quartz module or set ADMIXTURE_BIN." >&2
  exit 2
fi

branches=(adapterremoval fastp_merge)
ks=(2 3 4 5 6)
branch_idx=$((SLURM_ARRAY_TASK_ID / 50))
k_idx=$(((SLURM_ARRAY_TASK_ID % 50) / 10))
rep=$((SLURM_ARRAY_TASK_ID % 10 + 1))
branch="${branches[$branch_idx]}"
k="${ks[$k_idx]}"
prefix="$INPUT_RUN/plink/${branch}.ldpruned.uniqueid"

for ext in bed bim fam; do
  [[ -s "$prefix.$ext" ]] || { echo "ERROR: missing $prefix.$ext" >&2; exit 2; }
done

sample_count=$(wc -l < "$prefix.fam")
[[ "$sample_count" -eq 22 ]] || {
  echo "ERROR: expected 22 samples in $prefix.fam; found $sample_count" >&2
  exit 2
}

task_dir="$OUT_RUN/$branch/K${k}/rep$(printf '%02d' "$rep")"
mkdir -p "$task_dir"
ln -sfn "$prefix.bed" "$task_dir/input.bed"
ln -sfn "$prefix.bim" "$task_dir/input.bim"
ln -sfn "$prefix.fam" "$task_dir/input.fam"

seed=$((120000 + branch_idx * 10000 + k * 100 + rep))
cd "$task_dir"
"$ADMIXTURE_BIN" --cv=10 -j2 -s "$seed" input.bed "$k"
[[ -s "input.${k}.Q" && -s "input.${k}.P" ]] || {
  echo "ERROR: ADMIXTURE did not create Q/P outputs for $branch K=$k rep=$rep" >&2
  exit 1
}

echo "DONE branch=$branch K=$k replicate=$rep seed=$seed samples=$sample_count"
