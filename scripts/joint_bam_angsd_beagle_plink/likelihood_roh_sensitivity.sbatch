#!/usr/bin/env bash
#SBATCH --job-name=roh22_glsens
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-19%8
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_angsd_beagle_plink/glsens_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_angsd_beagle_plink/glsens_%A_%a.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
RUN="${RUN:?Submit with RUN=/path/to/20261205_001620}"
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"

branches=(adapterremoval fastp_merge)
configs=(
  "L1000_S100_H3_M20:1000:100:3:20"
  "L500_S100_H3_M20:500:100:3:20"
  "L1500_S100_H3_M20:1500:100:3:20"
  "L1000_S50_H3_M20:1000:50:3:20"
  "L1000_S150_H3_M20:1000:150:3:20"
  "L1000_S100_H1_M20:1000:100:1:20"
  "L1000_S100_H5_M20:1000:100:5:20"
  "L1000_S100_H3_M5:1000:100:3:5"
  "L1000_S100_H3_M10:1000:100:3:10"
  "L1000_S100_H3_M40:1000:100:3:40"
)

branch_idx=$((SLURM_ARRAY_TASK_ID / 10))
config_idx=$((SLURM_ARRAY_TASK_ID % 10))
branch="${branches[$branch_idx]}"
IFS=: read -r label min_kb min_snp max_het max_missing \
  <<< "${configs[$config_idx]}"

prefix="$RUN/work/${branch}"
[[ -s "${prefix}.tped" && -s "${prefix}.tfam" ]] || {
  echo "Missing TPED/TFAM input: $prefix" >&2
  exit 2
}

out="$RUN/likelihood_sensitivity/${branch}/${label}/roh"
mkdir -p "$(dirname "$out")"

"$PLINK" --tfile "$prefix" --chr-set 27 --allow-extra-chr --double-id \
  --homozyg --homozyg-kb "$min_kb" --homozyg-snp "$min_snp" \
  --homozyg-density 50 --homozyg-gap 1000 \
  --homozyg-window-snp 50 --homozyg-window-threshold 0.05 \
  --homozyg-window-het "$max_het" \
  --homozyg-window-missing "$max_missing" \
  --out "$out"

[[ -s "${out}.hom.indiv" ]] || {
  echo "PLINK did not create ${out}.hom.indiv" >&2
  exit 1
}
echo "DONE branch=$branch config=$label"
