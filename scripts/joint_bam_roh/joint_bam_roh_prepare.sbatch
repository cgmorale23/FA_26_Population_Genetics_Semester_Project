#!/usr/bin/env bash
#SBATCH --job-name=joint_roh_prep
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/prepare_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/prepare_%j.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_ROH_RUN:?Set JOINT_ROH_RUN}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_roh}"
module purge
module load gnu/14.2.0
module load bcftools/1.17

mkdir -p "$RUN/work" "$RUN/plink" "$RUN/roh" "$ROOT/slurm/logs/joint_bam_roh"
map="$RUN/work/chr_rename.tsv"
for chr in $(seq 1 27); do printf 'chr%s\t%s\n' "$chr" "$chr"; done > "$map"
regions=$(seq -s, -f 'chr%g' 1 27)
branches=(adapterremoval fastp_merge)

for branch in "${branches[@]}"; do
  list="$RUN/work/${branch}.bcf.list"
  : > "$list"
  for chr in $(seq 1 27); do
    bcf="$RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
    [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing chromosome BCF/index: $bcf" >&2; exit 2; }
    printf '%s\n' "$bcf" >> "$list"
  done
  raw="$RUN/work/${branch}.joint.raw.bcf"
  tmp="$RUN/work/${branch}.autosomes.partial.bcf"
  tmp2="$RUN/work/${branch}.autosomes.named.partial.bcf"
  final="$RUN/work/${branch}.autosomes.bcf"
  bcftools concat --threads "$SLURM_CPUS_PER_TASK" --file-list "$list" --output-type b --output "$raw"
  bcftools index --force "$raw"
  # Retain only autosomal biallelic SNP records and rename chr1..chr27 to PLINK numeric codes.
  bcftools view --regions "$regions" --min-alleles 2 --max-alleles 2 --types snps \
    --output-type u "$raw" \
    | bcftools annotate --rename-chrs "$map" --output-type b --output "$tmp"
  bcftools index --force "$tmp"
  # Strip non-autosomal contig declarations as well as records; PLINK otherwise rejects chrUn headers.
  header="$RUN/work/${branch}.autosomes.header"
  bcftools view --header-only "$tmp" | awk '
    /^##contig=/ {
      if ($0 !~ /^##contig=<ID=([1-9]|1[0-9]|2[0-7])([,>])/) next
    }
    { print }
  ' > "$header"
  bcftools reheader --header "$header" --output "$tmp2" "$tmp"
  bcftools index --force "$tmp2"
  mv "$tmp2" "$final"
  mv "$tmp2.csi" "$final.csi"
  if bcftools view --header-only "$final" | grep -q '^##contig=<ID=chrUn'; then
    echo "ERROR: chrUn declarations remain in $final" >&2; exit 2
  fi
  sample_count=$(bcftools query --list-samples "$final" | wc -l)
  (( sample_count == 22 )) || { echo "Expected 22 samples in $final; found $sample_count" >&2; exit 2; }
  bcftools index -s "$final" | awk '$1 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}' || {
    echo "Unexpected contigs in $final" >&2; exit 2;
  }
  echo "Prepared $final"
done

GRID_JOB=$(sbatch --parsable --array=1-20%8 --export=ALL,JOINT_ROH_RUN="$RUN" \
  "$SCRIPT_DIR/joint_bam_roh_sensitivity_array.sbatch")
GRID_JOB=${GRID_JOB%%;*}
AGG_JOB=$(sbatch --parsable --dependency="afterok:$GRID_JOB" --export=ALL,JOINT_ROH_RUN="$RUN" \
  "$SCRIPT_DIR/joint_bam_roh_aggregate.sbatch")
AGG_JOB=${AGG_JOB%%;*}
echo "Sensitivity array submitted: $GRID_JOB (20 one-factor-at-a-time scenarios)"
echo "Aggregator submitted: $AGG_JOB"
