#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/pca_plink_22}"
LOG_DIR="$ROOT/slurm/logs/pca_plink_22"
BAM_PUBLIC="$ROOT/mapping/sensitivity/public_roh/full_depth/deduplicated/pecnerova"
BAM_ZAMBIA="$ROOT/mapping/sensitivity/duplicate_cleanup_array/20261109_182300/outputs/pecnerova_zambia_dedup_removed"
REF="$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa"
RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"
RUN="$ROOT/qc/popgen/pca_plink_22/$RUN_ID"
mkdir -p "$LOG_DIR"
module purge
module load gnu/14.2.0
module load samtools/1.17

for f in pca_plink_22_array.sbatch pca_plink_22_finalize.sbatch; do
  [[ -r "$SCRIPT_DIR/$f" ]] || { echo "Missing script: $SCRIPT_DIR/$f" >&2; exit 1; }
done
[[ -s "$REF" && -s "$REF.fai" ]] || { echo "Missing reference/FAI: $REF" >&2; exit 1; }
[[ ! -e "$RUN" ]] || { echo "Run already exists: $RUN" >&2; exit 1; }

PUBLIC=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
BRANCHES=(adapterremoval current_fastp fastp_merge)
mkdir -p "$RUN/lists" "$RUN/calls" "$RUN/plink" "$RUN/metadata"
printf 'sample\tgroup\tbranch\tread_type\n' > "$RUN/metadata/sample_metadata.tsv"

for branch in "${BRANCHES[@]}"; do
  bamlist="$RUN/lists/${branch}_paired.bamlist"
  rgmap="$RUN/lists/${branch}_paired.read_groups.tsv"
  : > "$bamlist"; : > "$rgmap"
  for sample in "${PUBLIC[@]}"; do
    bam="$BAM_PUBLIC/$branch/$sample/${sample}.paired.Library1.dedup.bam"
    [[ -s "$bam" && -s "$bam.bai" ]] || { echo "Missing public BAM/index: $bam" >&2; exit 1; }
    printf '%s\n' "$bam" >> "$bamlist"
    printf '%s\tpublic\t%s\tpaired\n' "$sample" "$branch" >> "$RUN/metadata/sample_metadata.tsv"
  done
  for sample in "${ZAMBIA[@]}"; do
    bam="$BAM_ZAMBIA/$branch/dup_cleanup/${sample}.paired.Library1.dedup.bam"
    [[ -s "$bam" && -s "$bam.bai" ]] || { echo "Missing Zambia BAM/index: $bam" >&2; exit 1; }
    printf '%s\n' "$bam" >> "$bamlist"
    printf '%s\tZambia\t%s\tpaired\n' "$sample" "$branch" >> "$RUN/metadata/sample_metadata.tsv"
  done
  # Map each BAM read-group ID to the intended individual sample name.
  while IFS= read -r bam; do
    sample=$(basename "$bam" | cut -d. -f1)
    samtools view -H "$bam" | awk -F '\t' -v bam="$bam" -v sample="$sample" '
      $1 == "@RG" {
        id=""; for (i=2; i<=NF; i++) if ($i ~ /^ID:/) {id=$i; sub(/^ID:/,"",id)}
        if (id != "") print id "\t" bam "\t" sample
      }' >> "$rgmap"
  done < "$bamlist"
  [[ -s "$rgmap" ]] || { echo "No read groups found: $rgmap" >&2; exit 1; }
done

printf '%s\n' "$RUN" > "$ROOT/qc/popgen/pca_plink_22/LATEST_RUN"
export ROOT RUN
CALL=$(sbatch --parsable --array=1-81%6 --export=ALL,ROOT,RUN "$SCRIPT_DIR/pca_plink_22_array.sbatch")
CALL=${CALL%%;*}
FINAL=$(sbatch --parsable --dependency="afterok:$CALL" --export=ALL,ROOT,RUN "$SCRIPT_DIR/pca_plink_22_finalize.sbatch")
FINAL=${FINAL%%;*}
echo "Run directory: $RUN"
echo "Joint genotype array: $CALL (3 paired branches x 27 autosomes)"
echo "PLINK/QC/PCA finalizer: $FINAL (after successful array completion)"
