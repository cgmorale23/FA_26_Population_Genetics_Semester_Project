#!/usr/bin/env bash
#SBATCH --job-name=joint_roh_call
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/call_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/call_%A_%a.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_ROH_RUN:?Set JOINT_ROH_RUN}"
REF="${JOINT_ROH_REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
module purge
module load gnu/14.2.0
module load bcftools/1.17

(( SLURM_ARRAY_TASK_ID >= 1 && SLURM_ARRAY_TASK_ID <= 54 )) || { echo "Unexpected array task ID" >&2; exit 2; }
task=$((SLURM_ARRAY_TASK_ID - 1))
branches=(adapterremoval fastp_merge)
branch=${branches[$((task / 27))]}
chr=$((task % 27 + 1))
bamlist="$RUN/lists/${branch}.bamlist"
samples="$RUN/metadata/${branch}.samples.txt"
outdir="$RUN/calls/$branch/chr$chr"
out="$outdir/${branch}.chr${chr}.bcf"
mkdir -p "$outdir"
[[ -s "$bamlist" && $(wc -l < "$bamlist") -eq 22 ]] || { echo "Bad BAM list: $bamlist" >&2; exit 2; }

# One joint BAM per individual. Ignore embedded RG sample labels so each BAM is one sample,
# then explicitly reheader the 22 output samples in the same order as the BAM list.
tmp="$out.partial.${SLURM_JOB_ID}"
tmp_named="$out.named.partial.${SLURM_JOB_ID}"
trap 'rm -f "$tmp" "$tmp.csi" "$tmp_named" "$tmp_named.csi"' EXIT
bcftools mpileup --threads "$SLURM_CPUS_PER_TASK" --ignore-RG \
  --fasta-ref "$REF" --regions "chr${chr}" --min-MQ 30 --min-BQ 25 \
  --annotate FORMAT/DP,FORMAT/AD --bam-list "$bamlist" --output-type u \
  | bcftools call --threads "$SLURM_CPUS_PER_TASK" --multiallelic-caller --variants-only \
      --format-fields GQ --output-type b --output "$tmp"
[[ -s "$tmp" ]] || { echo "No BCF created for $branch chr$chr" >&2; exit 1; }
bcftools reheader --samples "$samples" --output "$tmp_named" "$tmp"
bcftools index --force "$tmp_named"
[[ $(bcftools query --list-samples "$tmp_named" | wc -l) -eq 22 ]] || { echo "Expected 22 samples in $tmp_named" >&2; exit 1; }
mv "$tmp_named" "$out"
mv "$tmp_named.csi" "$out.csi"
trap - EXIT
bcftools index -s "$out" >/dev/null
echo "DONE branch=$branch chromosome=chr$chr output=$out"
