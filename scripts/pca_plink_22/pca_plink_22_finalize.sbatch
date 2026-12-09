#!/usr/bin/env bash
#SBATCH --job-name=pca22_plink
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/pca_plink_22/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/pca_plink_22/finalize_%j.err
set -euo pipefail
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${RUN:?RUN not provided}"
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"
module purge
module load gnu/14.2.0
module load bcftools/1.17
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }
mkdir -p "$RUN/work"
for branch in adapterremoval current_fastp fastp_merge; do
  list="$RUN/work/${branch}.bcf.list"
  : > "$list"
  for chr in $(seq 1 27); do
    f="$RUN/calls/$branch/chr${chr}/${branch}.chr${chr}.bcf"
    [[ -s "$f" && -s "$f.csi" ]] || { echo "Missing chromosome BCF/index: $f" >&2; exit 2; }
    printf '%s\n' "$f" >> "$list"
  done
  merged="$RUN/work/${branch}.autosomes.bcf"
  filtered="$RUN/work/${branch}.qc.bcf"
  prefix="$RUN/plink/${branch}.qc"
  mkdir -p "$RUN/plink"
  if [[ -s "$merged" ]]; then
    echo "REUSE existing autosomal BCF: $merged"
  else
    bcftools concat --threads 4 --file-list "$list" --output-type b --output "$merged"
  fi
  [[ -s "$merged.csi" ]] || bcftools index --force "$merged"

  # Reuse an existing filtered BCF; otherwise apply cohort MAF and missingness filters.
  if [[ -s "$filtered" ]]; then
    echo "REUSE existing filtered BCF: $filtered"
  else
    bcftools +fill-tags "$merged" -Ou -- -t MAF,F_MISSING \
      | bcftools view --include 'INFO/MAF >= 0.05 && INFO/F_MISSING <= 0.10' \
          --output-type b --output "$filtered"
  fi
  [[ -s "$filtered.csi" ]] || bcftools index --force "$filtered"

  "$PLINK" \
  --bcf "$filtered" \
  --chr-set 27 \
  --allow-extra-chr \
  --double-id \
  --make-bed \
  --out "$prefix"
  # LD-pruned set for PCA and ancestry estimation (ADMIXTURE can use the same BED set).
  "$PLINK" --bfile "$prefix" --indep-pairwise 50 5 0.2 --out "$RUN/plink/${branch}.ld"
  "$PLINK" --bfile "$prefix" --extract "$RUN/plink/${branch}.ld.prune.in" \
    --make-bed --out "$RUN/plink/${branch}.ldpruned"
  "$PLINK" --bfile "$RUN/plink/${branch}.ldpruned" --pca 10 \
    --out "$RUN/plink/${branch}.ldpruned.pca"
  bcftools stats -s - "$filtered" > "$RUN/plink/${branch}.bcf_stats.txt"
done
echo "Completed PLINK datasets, LD-pruned datasets, and PCA scores: $RUN/plink"
echo "Sample metadata: $RUN/metadata/sample_metadata.tsv"
