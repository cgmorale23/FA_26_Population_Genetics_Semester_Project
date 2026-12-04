#!/usr/bin/env bash
#SBATCH --job-name=joint_roh_grid
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/grid_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/grid_%A_%a.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_ROH_RUN:?Set JOINT_ROH_RUN}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
module purge
module load gnu/14.2.0
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }

# Ten unique one-factor-at-a-time scenarios per branch; scenario 1 is the shared baseline.
# Minimum SNP count, window heterozygotes, and window missingness are varied one factor at a time.
scenario=$(((SLURM_ARRAY_TASK_ID - 1) % 10 + 1))
branch_index=$(((SLURM_ARRAY_TASK_ID - 1) / 10))
branches=(adapterremoval fastp_merge)
branch=${branches[$branch_index]}
lengths=(1000 500 1500 1000 1000 1000 1000 1000 1000 1000)
snps=(100 100 100 50 150 100 100 100 100 100)
hets=(3 3 3 3 3 1 5 3 3 3)
missings=(20 20 20 20 20 20 20 5 10 40)
L=${lengths[$((scenario - 1))]}
S=${snps[$((scenario - 1))]}
H=${hets[$((scenario - 1))]}
M=${missings[$((scenario - 1))]}
input="$RUN/work/${branch}.autosomes.bcf"
prefix="$RUN/roh/${branch}/L${L}_S${S}_H${H}_M${M}/roh"
mkdir -p "$(dirname "$prefix")"
[[ -s "$input" && -s "$input.csi" ]] || { echo "Missing prepared BCF: $input" >&2; exit 2; }

"$PLINK" --bcf "$input" --chr-set 27 --double-id --memory 20000 --homozyg \
  --homozyg-kb "$L" --homozyg-snp "$S" --homozyg-density 50 --homozyg-gap 1000 \
  --homozyg-window-snp 50 --homozyg-window-threshold 0.05 \
  --homozyg-window-het "$H" --homozyg-window-missing "$M" --out "$prefix"
[[ -s "$prefix.hom" && -s "$prefix.hom.indiv" ]] || {
  echo "PLINK ROH output missing for $branch scenario $scenario" >&2; exit 1;
}
echo "DONE branch=$branch scenario=$scenario length_kb=$L min_snps=$S window_het=$H window_missing=$M"
