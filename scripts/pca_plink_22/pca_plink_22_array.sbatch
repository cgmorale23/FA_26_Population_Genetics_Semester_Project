#!/usr/bin/env bash
#SBATCH --job-name=pca22_call
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/pca_plink_22/call_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/pca_plink_22/call_%A_%a.err
set -euo pipefail
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${RUN:?RUN not provided}"
module purge
module load gnu/14.2.0
module load samtools/1.17
module load bcftools/1.17
REF="$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa"
BRANCHES=(adapterremoval current_fastp fastp_merge)
TASK=$((SLURM_ARRAY_TASK_ID - 1))
BRANCH_INDEX=$((TASK / 27))
CHR=$((TASK % 27 + 1))
BRANCH="${BRANCHES[$BRANCH_INDEX]}"
LIST="$RUN/lists/${BRANCH}_paired.bamlist"
RGMAP="$RUN/lists/${BRANCH}_paired.read_groups.tsv"
OUTDIR="$RUN/calls/${BRANCH}/chr${CHR}"
OUT="$OUTDIR/${BRANCH}.chr${CHR}.bcf"
PARTIAL="$OUT.partial.${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$OUTDIR"
[[ -s "$LIST" && -s "$RGMAP" ]] || { echo "Missing BAM list/RG map for $BRANCH" >&2; exit 2; }
[[ ! -e "$OUT" && ! -e "$OUT.csi" ]] || { echo "Refusing to overwrite $OUT" >&2; exit 3; }
mapfile -t BAMS < "$LIST"
(( ${#BAMS[@]} == 22 )) || { echo "Expected 22 BAMs; found ${#BAMS[@]}" >&2; exit 2; }
trap 'rm -f "$PARTIAL" "$PARTIAL.csi"' EXIT
echo "Calling branch=$BRANCH chromosome=chr${CHR} samples=22"
bcftools mpileup --threads "$SLURM_CPUS_PER_TASK" --fasta-ref "$REF" \
  --regions "chr${CHR}" --min-MQ 30 --min-BQ 25 --per-sample-mF \
  --annotate FORMAT/DP,FORMAT/AD --read-groups "$RGMAP" --output-type u "${BAMS[@]}" \
| bcftools call --threads "$SLURM_CPUS_PER_TASK" --multiallelic-caller --variants-only --output-type u \
| bcftools view --threads "$SLURM_CPUS_PER_TASK" --types snps --min-alleles 2 --max-alleles 2 --output-type b --output "$PARTIAL"
bcftools index --force "$PARTIAL"
mv "$PARTIAL" "$OUT"
mv "$PARTIAL.csi" "$OUT.csi"
trap - EXIT
echo "PASS $OUT records=$(bcftools index --nrecords "$OUT")"
