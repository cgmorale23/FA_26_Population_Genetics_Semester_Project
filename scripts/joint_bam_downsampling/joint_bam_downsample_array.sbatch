#!/usr/bin/env bash
#SBATCH --job-name=joint_ds
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampling/downsample_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampling/downsample_%A_%a.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
DS_RUN="${JOINT_DS_RUN:?Set JOINT_DS_RUN}"
module purge
module load gnu/14.2.0
module load samtools/1.17

row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$DS_RUN/downsample_manifest.tsv")
[[ -n "$row" ]] || { echo "No manifest row for task $SLURM_ARRAY_TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r branch sample bam observed target fraction <<< "$row"
[[ -s "$bam" ]] || { echo "Missing source BAM: $bam" >&2; exit 2; }
awk -v f="$fraction" 'BEGIN {exit !(f>0 && f<1)}' || { echo "Invalid sampling fraction: $fraction" >&2; exit 2; }

outdir="$DS_RUN/bams/$branch/$sample"
mkdir -p "$outdir"
out="$outdir/${sample}.joint.downsampled.bam"
tmp="$out.partial.${SLURM_JOB_ID}"
[[ ! -e "$out" && ! -e "$out.bai" ]] || { echo "Refusing to overwrite existing output: $out" >&2; exit 2; }
trap 'rm -f "$tmp" "$tmp.bai"' EXIT

# One joint BAM is sampled once, preserving the paired/merged/collapsed composition in expectation.
# samtools subsampling keeps paired reads as templates, rather than separating mates.
samtools view --threads "$SLURM_CPUS_PER_TASK" --bam \
  --subsample-seed "${SEED:-271828}" --subsample "$fraction" \
  --output "$tmp" "$bam"
samtools quickcheck "$tmp"
samtools index --threads 2 "$tmp"
mv "$tmp" "$out"
mv "$tmp.bai" "$out.bai"
samtools quickcheck "$out"

# Record achieved autosomal depth after sampling, using the same depth definition as the input summary.
samtools coverage -q 20 -d 0 --ff UNMAP,SECONDARY,QCFAIL,SUPPLEMENTARY,DUP "$out" \
  | awk -v branch="$branch" -v sample="$sample" -v observed="$observed" -v target="$target" -v fraction="$fraction" -v bam="$out" '
      BEGIN {OFS="\t"}
      $1 !~ /^#/ && $1 ~ /^chr([1-9]|1[0-9]|2[0-7])$/ {
        n=$3-$2+1; bases+=n; covered+=$5; depth_sum+=n*$7; nchr++
      }
      END {
        if(nchr!=27 || bases==0) exit 2
        printf "%s\t%s\t%.6f\t%.6f\t%.6f\t%.6f\t%s\n",
          branch,sample,observed,target,fraction,depth_sum/bases,bam
      }
    ' > "$DS_RUN/actual_depth/${branch}.${sample}.tsv"
trap - EXIT
echo "DONE $branch $sample fraction=$fraction target=${target}x output=$out"
