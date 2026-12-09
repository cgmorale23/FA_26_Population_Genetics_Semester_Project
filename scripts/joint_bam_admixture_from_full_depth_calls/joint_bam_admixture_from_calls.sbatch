#!/usr/bin/env bash
#SBATCH --job-name=joint_popplink
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_admixture_from_full_depth_calls/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_admixture_from_full_depth_calls/finalize_%j.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
CALL_RUN="${JOINT_CALL_RUN:?Set JOINT_CALL_RUN}"
RUN="${JOINT_POPGEN_RUN:?Set JOINT_POPGEN_RUN}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
module purge
module load gnu/14.2.0
module load bcftools/1.17
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }
mkdir -p "$RUN/work" "$RUN/plink"
printf '%s\n' "$CALL_RUN" > "$RUN/source_full_depth_joint_call_run.txt"

map="$RUN/work/chr_rename.tsv"
for chr in $(seq 1 27); do printf 'chr%s\t%s\n' "$chr" "$chr"; done > "$map"
regions=$(seq -s, -f 'chr%g' 1 27)
branches=(adapterremoval fastp_merge)

for branch in "${branches[@]}"; do
  list="$RUN/work/${branch}.bcf.list"
  : > "$list"
  for chr in $(seq 1 27); do
    bcf="$CALL_RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
    [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing BCF/index: $bcf" >&2; exit 2; }
    printf '%s\n' "$bcf" >> "$list"
  done

  raw="$RUN/work/${branch}.allchr.bcf"
  filtered_tmp="$RUN/work/${branch}.filtered.partial.bcf"
  header="$RUN/work/${branch}.autosomes.header"
  clean="$RUN/work/${branch}.autosomes.filtered.bcf"
  id_tmp="$RUN/work/${branch}.id.partial.bcf"
  final="$RUN/work/${branch}.autosomes.filtered.id.bcf"

  bcftools concat --threads "$SLURM_CPUS_PER_TASK" --file-list "$list" --output-type b --output "$raw"
  bcftools index --force "$raw"
  # Hard calls from the full-depth joint-BAM call set; calculate MAF/missingness across the 22-sample panel.
  bcftools view --regions "$regions" --min-alleles 2 --max-alleles 2 --types snps \
    --output-type u "$raw" \
    | bcftools annotate --rename-chrs "$map" --output-type u \
    | bcftools +fill-tags --output-type u -- -t MAF,F_MISSING \
    | bcftools view --include 'INFO/MAF >= 0.05 && INFO/F_MISSING <= 0.10' \
        --output-type b --output "$filtered_tmp"
  bcftools index --force "$filtered_tmp"

  # Remove non-autosomal contig declarations from the header; PLINK rejects chrUn header entries.
  bcftools view --header-only "$filtered_tmp" | awk '
    /^##contig=/ {
      if ($0 !~ /^##contig=<ID=([1-9]|1[0-9]|2[0-7])([,>])/) next
    }
    { print }
  ' > "$header"
  bcftools reheader --header "$header" --output "$clean" "$filtered_tmp"
  bcftools index --force "$clean"
  [[ $(bcftools query --list-samples "$clean" | wc -l) -eq 22 ]] || { echo "Expected 22 samples in $clean" >&2; exit 2; }
  bcftools index -s "$clean" | awk '$1 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}' || {
    echo "Unexpected non-autosomal contigs in $clean" >&2; exit 2;
  }

  # Assign deterministic unique IDs before PLINK and cross-branch intersection.
  bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' --output-type b --output "$id_tmp" "$clean"
  bcftools index --force "$id_tmp"
  mv "$id_tmp" "$final"
  mv "$id_tmp.csi" "$final.csi"
  echo "Filtered BCF ready: $final"
done

# Create the exact same QC-passing SNP list for both branch inputs.
bcftools query --format='%ID\n' "$RUN/work/adapterremoval.autosomes.filtered.id.bcf" | sort -u > "$RUN/work/adapterremoval.ids"
bcftools query --format='%ID\n' "$RUN/work/fastp_merge.autosomes.filtered.id.bcf" | sort -u > "$RUN/work/fastp_merge.ids"
comm -12 "$RUN/work/adapterremoval.ids" "$RUN/work/fastp_merge.ids" > "$RUN/work/common_ids.txt"
[[ -s "$RUN/work/common_ids.txt" ]] || { echo "No shared SNPs after branch-specific QC" >&2; exit 2; }

printf 'branch\tcommon_qc_snps\tld_pruned_snps\tn_samples\n' > "$RUN/joint_admixture_input_metrics.tsv"
for branch in "${branches[@]}"; do
  source_bcf="$RUN/work/${branch}.autosomes.filtered.id.bcf"
  common_bcf="$RUN/work/${branch}.common_snps.bcf"
  raw_prefix="$RUN/plink/${branch}.common"
  bcftools view --include "ID=@$RUN/work/common_ids.txt" --output-type b \
    --output "$common_bcf" "$source_bcf"
  bcftools index --force "$common_bcf"
  "$PLINK" --bcf "$common_bcf" --chr-set 27 --double-id --memory 40000 \
    --make-bed --out "$raw_prefix"
  [[ $(wc -l < "$raw_prefix.fam") -eq 22 ]] || { echo "Expected 22 samples in $raw_prefix.fam" >&2; exit 2; }
  raw_n=$(wc -l < "$raw_prefix.bim")
  if [[ "$branch" == adapterremoval ]]; then
    "$PLINK" --bfile "$raw_prefix" --chr-set 27 --memory 40000 \
      --indep-pairwise 50 5 0.2 --out "$RUN/plink/common_sites.ld"
    [[ -s "$RUN/plink/common_sites.ld.prune.in" ]] || { echo "No LD-pruned SNPs" >&2; exit 2; }
  fi
  out_prefix="$RUN/plink/${branch}.common.ldpruned"
  "$PLINK" --bfile "$raw_prefix" --chr-set 27 --memory 40000 \
    --extract "$RUN/plink/common_sites.ld.prune.in" --make-bed --out "$out_prefix"
  [[ $(wc -l < "$out_prefix.fam") -eq 22 ]] || { echo "Expected 22 final sample records" >&2; exit 2; }
  pruned_n=$(wc -l < "$out_prefix.bim")
  printf '%s\t%s\t%s\t22\n' "$branch" "$raw_n" "$pruned_n" >> "$RUN/joint_admixture_input_metrics.tsv"
  "$PLINK" --bfile "$out_prefix" --chr-set 27 --memory 40000 --pca 10 \
    --out "$RUN/plink/${branch}.common.ldpruned.pca"
done

cut -f2 "$RUN/plink/adapterremoval.common.ldpruned.bim" > "$RUN/work/adapterremoval.pruned.ids"
cut -f2 "$RUN/plink/fastp_merge.common.ldpruned.bim" > "$RUN/work/fastp_merge.pruned.ids"
cmp "$RUN/work/adapterremoval.pruned.ids" "$RUN/work/fastp_merge.pruned.ids"
echo "PASS: full-depth joint-call PLINK inputs generated; both branches have the same LD-pruned SNP IDs."
echo "Metrics: $RUN/joint_admixture_input_metrics.tsv"
