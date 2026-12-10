#!/usr/bin/env bash
#SBATCH --job-name=joint_branch
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_admixture_branch_specific/branch_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_admixture_branch_specific/branch_%A_%a.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
CALL_RUN="${JOINT_CALL_RUN:?Set JOINT_CALL_RUN to the full-depth joint-call run}"
RUN="${JOINT_BRANCH_RUN:?Set JOINT_BRANCH_RUN to a new output directory}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
module purge
module load gnu/14.2.0
module load bcftools/1.17
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }

case "$SLURM_ARRAY_TASK_ID" in
  1) branch=adapterremoval ;;
  2) branch=fastp_merge ;;
  *) echo "Unexpected array task: $SLURM_ARRAY_TASK_ID" >&2; exit 2 ;;
esac

mkdir -p "$RUN/work" "$RUN/plink"
printf '%s\n' "$CALL_RUN" > "$RUN/source_full_depth_joint_call_run.txt"
list="$RUN/work/${branch}.bcf.list"
: > "$list"
for chr in $(seq 1 27); do
  bcf="$CALL_RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
  [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing BCF/index: $bcf" >&2; exit 2; }
  printf '%s\n' "$bcf" >> "$list"
done

map="$RUN/work/${branch}.chr_rename.tsv"
for chr in $(seq 1 27); do printf 'chr%s\t%s\n' "$chr" "$chr"; done > "$map"
regions=$(seq -s, -f 'chr%g' 1 27)
raw="$RUN/work/${branch}.allchr.bcf"
filtered_tmp="$RUN/work/${branch}.filtered.partial.bcf"
header="$RUN/work/${branch}.autosomes.header"
clean="$RUN/work/${branch}.autosomes.filtered.bcf"
final="$RUN/work/${branch}.autosomes.filtered.id.bcf"

bcftools concat --threads "$SLURM_CPUS_PER_TASK" --file-list "$list" --output-type b --output "$raw"
bcftools index --force "$raw"
bcftools view --regions "$regions" --min-alleles 2 --max-alleles 2 --types snps \
  --output-type u "$raw" \
  | bcftools annotate --rename-chrs "$map" --output-type u \
  | bcftools +fill-tags --output-type u -- -t MAF,F_MISSING \
  | bcftools view --include 'INFO/MAF >= 0.05 && INFO/F_MISSING <= 0.10' \
      --output-type b --output "$filtered_tmp"
bcftools index --force "$filtered_tmp"

# Remove non-autosomal contig declarations; PLINK rejects chrUn header entries.
bcftools view --header-only "$filtered_tmp" | awk '
  /^##contig=/ {
    if ($0 !~ /^##contig=<ID=([1-9]|1[0-9]|2[0-7])([,>])/) next
  }
  { print }
' > "$header"
bcftools reheader --header "$header" --output "$clean" "$filtered_tmp"
bcftools index --force "$clean"
[[ $(bcftools query --list-samples "$clean" | wc -l) -eq 22 ]] || {
  echo "Expected 22 samples in $clean" >&2; exit 2;
}
bcftools index -s "$clean" | awk '$1 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}' || {
  echo "Unexpected non-autosomal contigs in $clean" >&2; exit 2;
}

id_tmp="$RUN/work/${branch}.id.partial.bcf"
bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' --output-type b --output "$id_tmp" "$clean"
bcftools index --force "$id_tmp"
mv "$id_tmp" "$final"
mv "$id_tmp.csi" "$final.csi"

raw_prefix="$RUN/plink/${branch}.branch_specific"
"$PLINK" --bcf "$final" --chr-set 27 --double-id --memory 40000 --make-bed --out "$raw_prefix"
[[ $(wc -l < "$raw_prefix.fam") -eq 22 ]] || { echo "Expected 22 samples in $raw_prefix.fam" >&2; exit 2; }
raw_n=$(wc -l < "$raw_prefix.bim")
"$PLINK" --bfile "$raw_prefix" --chr-set 27 --memory 40000 \
  --indep-pairwise 50 5 0.2 --out "$RUN/plink/${branch}.branch_specific.ld"
[[ -s "$RUN/plink/${branch}.branch_specific.ld.prune.in" ]] || {
  echo "No branch-specific LD-pruned SNPs for $branch" >&2; exit 2;
}
out_prefix="$RUN/plink/${branch}.branch_specific.ldpruned"
"$PLINK" --bfile "$raw_prefix" --chr-set 27 --memory 40000 \
  --extract "$RUN/plink/${branch}.branch_specific.ld.prune.in" --make-bed --out "$out_prefix"
[[ $(wc -l < "$out_prefix.fam") -eq 22 ]] || { echo "Expected 22 final samples" >&2; exit 2; }
pruned_n=$(wc -l < "$out_prefix.bim")

# Historical CV jobs read this prefix. Link it to the branch-specific
# joint-BAM hard-call PLINK input, and reject any conflicting existing file.
cv_prefix="$RUN/plink/${branch}.ldpruned.uniqueid"
for ext in bed bim fam; do
  source_file="$out_prefix.$ext"
  link="$cv_prefix.$ext"
  if [[ -e "$link" || -L "$link" ]]; then
    [[ -L "$link" && "$(readlink -f "$link")" == "$(readlink -f "$source_file")" ]] || {
      echo "Conflicting ADMIXTURE input: $link" >&2
      exit 2
    }
  else
    ln -s "$(basename "$source_file")" "$link"
  fi
done
"$PLINK" --bfile "$out_prefix" --chr-set 27 --memory 40000 --pca 10 \
  --out "$RUN/plink/${branch}.branch_specific.ldpruned.pca"
printf '%s\tbranch_specific\t%s\t%s\t22\n' "$branch" "$raw_n" "$pruned_n" \
  > "$RUN/plink/${branch}.branch_specific.metrics.tsv"
echo "PASS: $branch branch-specific PLINK/PCA files completed in $RUN/plink"
