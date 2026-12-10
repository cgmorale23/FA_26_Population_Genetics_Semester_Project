#!/usr/bin/env bash
#SBATCH --job-name=joint_bam
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --array=1-44%8
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/joint_bam_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/joint_bam_%A_%a.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
RUN="${IMP22_RUN:?Set IMP22_RUN to the existing imputation run directory}"

module purge
module load gnu/14.2.0
module load samtools/1.17

task=$((SLURM_ARRAY_TASK_ID - 1))
if (( task < 22 )); then
    panel="adapterremoval"
    paired_list="$RUN/lists/adapterremoval_paired.bamlist"
    other_list="$RUN/lists/adapterremoval_collapsed.bamlist"
    other_type="collapsed"
    sample_index=$((task + 1))
else
    panel="fastp_merge"
    paired_list="$RUN/lists/fastp_merge_paired.bamlist"
    other_list="$RUN/lists/fastp_merge_merged.bamlist"
    other_type="merged"
    sample_index=$((task - 21))
fi

paired=$(sed -n "${sample_index}p" "$paired_list")
other=$(sed -n "${sample_index}p" "$other_list")

[[ -s "$paired" && -s "$other" ]] || {
    echo "Missing input BAM for $panel sample index $sample_index" >&2
    exit 1
}

sample=$(basename "$paired" | sed -E 's/\.paired\..*$//')
other_sample=$(basename "$other" | sed -E "s/\\.${other_type}\\..*$//")
[[ "$sample" == "$other_sample" ]] || {
    echo "Sample mismatch: $paired vs $other" >&2
    exit 1
}

out_dir="$RUN/joint_bams/$panel"
out="$out_dir/${sample}.paired_plus_${other_type}.dedup.bam"
mkdir -p "$out_dir"

if [[ -s "$out" && -s "$out.bai" ]] &&
   samtools quickcheck "$out" >/dev/null 2>&1; then
    echo "SKIP valid output: $out"
    exit 0
fi

if [[ -e "$out" || -e "$out.bai" ]]; then
    echo "ERROR: output exists but is incomplete or invalid: $out" >&2
    exit 1
fi

tmp="$out.partial.${SLURM_JOB_ID}"
trap 'rm -f "$tmp" "$tmp.bai"' EXIT

samtools quickcheck "$paired"
samtools quickcheck "$other"
samtools merge -@ 8 -o "$tmp" "$paired" "$other"
samtools quickcheck "$tmp"
samtools index -@ 2 -o "$tmp.bai" "$tmp"

mv "$tmp" "$out"
mv "$tmp.bai" "$out.bai"
trap - EXIT

echo "DONE panel=$panel sample=$sample output=$out"
