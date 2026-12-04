#!/usr/bin/env bash
#SBATCH --job-name=joint_depth
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=06:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampling/depth_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampling/depth_%A_%a.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_DEPTH_RUN:?Set JOINT_DEPTH_RUN}"
module purge
module load gnu/14.2.0
module load samtools/1.17

row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$RUN/bam_manifest.tsv")
[[ -n "$row" ]] || { echo "No manifest row for task $SLURM_ARRAY_TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r branch sample cohort bam <<< "$row"
[[ -s "$bam" ]] || { echo "Missing BAM: $bam" >&2; exit 2; }

out="$RUN/tasks/task_$(printf '%03d' "$SLURM_ARRAY_TASK_ID").tsv"
tmp="$out.partial.${SLURM_JOB_ID}"
trap 'rm -f "$tmp"' EXIT

# Same coverage definition used in the prior public depth summaries: MQ >=20,
# excluding unmapped, secondary, QC-fail, supplementary, and duplicate records.
samtools coverage -q 20 -d 0 \
  --ff UNMAP,SECONDARY,QCFAIL,SUPPLEMENTARY,DUP "$bam" \
  | awk -v branch="$branch" -v sample="$sample" -v cohort="$cohort" -v bam="$bam" '
      BEGIN { OFS="\t" }
      $1 !~ /^#/ && $1 ~ /^chr([1-9]|1[0-9]|2[0-7])$/ {
        n=$3-$2+1
        bases+=n
        covered+=$5
        depth_sum+=n*$7
        nchr++
      }
      END {
        if (nchr!=27 || bases==0) {
          printf "ERROR: expected 27 autosomes, found %d\n", nchr > "/dev/stderr"
          exit 2
        }
        printf "%s\t%s\t%s\t%s\t%.0f\t%.0f\t%.6f\t%.6f\n",
          branch,sample,cohort,bam,bases,covered,100*covered/bases,depth_sum/bases
      }
    ' > "$tmp"
mv "$tmp" "$out"
trap - EXIT
echo "DONE $branch $sample"
