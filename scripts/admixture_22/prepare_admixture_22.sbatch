#!/usr/bin/env bash
#SBATCH --job-name=admx22_prep
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=16:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/prepare_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/prepare_%j.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
PCA_RUN="${PCA_RUN:?Pass PCA_RUN pointing to the pca_plink_22 run}"
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"

module purge
module load gnu/14.2.0
module load bcftools/1.17

[[ -d "$PCA_RUN/calls" ]] || {
    echo "ERROR: no calls directory in PCA_RUN: $PCA_RUN" >&2
    exit 2
}
[[ -x "$PLINK" ]] || {
    echo "ERROR: PLINK not found: $PLINK" >&2
    exit 2
}

OUT="$ROOT/qc/popgen/admixture_22/${PCA_RUN##*/}_${SLURM_JOB_ID}"
WORK="$OUT/work"
mkdir -p "$WORK" "$OUT/plink"

CHR_MAP="$WORK/chr_rename.tsv"
LIST="$WORK/bcf.list"
METRICS="$OUT/admixture_input_metrics.tsv"

for chr in $(seq 1 27); do
    printf 'chr%s\t%s\n' "$chr" "$chr"
done > "$CHR_MAP"

REGIONS=$(seq -s, -f 'chr%g' 1 27)

printf 'branch\tqc_snps\tld_pruned_snps\tn_samples\n' > "$METRICS"

for branch in adapterremoval current_fastp fastp_merge; do
    echo "===== Prepare $branch ====="
    : > "$LIST"

    for chr in $(seq 1 27); do
        f="$PCA_RUN/calls/$branch/chr${chr}/${branch}.chr${chr}.bcf"
        [[ -s "$f" && -s "$f.csi" ]] || {
            echo "ERROR: missing BCF or index: $f" >&2
            exit 2
        }
        printf '%s\n' "$f" >> "$LIST"
    done

    MERGED="$WORK/${branch}.concat.bcf"
    FILTERED="$WORK/${branch}.autosomes.qc.bcf"
    RAW="$OUT/plink/${branch}.qc"
    PRUNED="$OUT/plink/${branch}.ldpruned"

    bcftools concat --threads 4 --file-list "$LIST" \
        --output-type b --output "$MERGED"
    bcftools index --force "$MERGED"

    # Keep autosomal, biallelic SNPs; rename chr1..chr27 to 1..27.
    # Then retain cohort MAF >= 0.05 and missingness <= 10%.
    bcftools view --regions "$REGIONS" --min-alleles 2 --max-alleles 2 \
        --types snps --output-type u "$MERGED" \
      | bcftools annotate --rename-chrs "$CHR_MAP" --output-type u \
      | bcftools +fill-tags --output-type u -- -t MAF,F_MISSING \
      | bcftools view --include 'INFO/MAF >= 0.05 && INFO/F_MISSING <= 0.10' \
            --output-type b --output "$FILTERED"

    HEADER="$WORK/${branch}.plink.header"
    PLINK_BCF="$WORK/${branch}.autosomes.qc.plink.bcf"

    bcftools view -h "$FILTERED" |
      awk '
        /^##contig=/ {
          if ($0 !~ /^##contig=<ID=([1-9]|1[0-9]|2[0-7])([,>])/) next
        }
        { print }
      ' > "$HEADER"

    bcftools reheader --header "$HEADER" \
      --output "$PLINK_BCF" "$FILTERED"
    bcftools index --force "$PLINK_BCF"

    if bcftools view -h "$PLINK_BCF" | grep -q '^##contig=<ID=chrUn'; then
      echo "ERROR: chrUn header declarations remain in $PLINK_BCF" >&2
      exit 2
    fi


    bcftools index --force "$FILTERED"

    n_samples=$(bcftools query --list-samples "$FILTERED" | wc -l)
    if (( n_samples != 22 )); then
        echo "ERROR: expected 22 samples in $FILTERED; found $n_samples" >&2
        exit 2
    fi

    if ! bcftools query --format='%CHROM\n' "$FILTERED" \
        | awk '$0 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}'; then
        echo "ERROR: non-autosomal chromosomes remain in $FILTERED" >&2
        exit 2
    fi

    "$PLINK" --bcf "$PLINK_BCF" --chr-set 27 --double-id \
        --memory 40000 --make-bed --out "$RAW"

    "$PLINK" --bfile "$RAW" --chr-set 27 --memory 40000 \
        --indep-pairwise 50 5 0.2 --out "$OUT/plink/${branch}.ld"

    [[ -s "$OUT/plink/${branch}.ld.prune.in" ]] || {
        echo "ERROR: no LD-pruned SNPs for $branch" >&2
        exit 2
    }

    "$PLINK" --bfile "$RAW" --chr-set 27 --memory 40000 \
        --extract "$OUT/plink/${branch}.ld.prune.in" \
        --make-bed --out "$PRUNED"

    qc_snps=$(wc -l < "$RAW.bim")
    pruned_snps=$(wc -l < "$PRUNED.bim")
    printf '%s\t%s\t%s\t%s\n' \
        "$branch" "$qc_snps" "$pruned_snps" "$n_samples" >> "$METRICS"

    rm -f "$MERGED" "$MERGED.csi" "$FILTERED" "$FILTERED.csi" "$PLINK_BCF" "$PLINK_BCF.csi" "$HEADER"
done

if [[ -s "$PCA_RUN/metadata/sample_metadata.tsv" ]]; then
    cp "$PCA_RUN/metadata/sample_metadata.tsv" "$OUT/sample_metadata.tsv"
fi

printf '%s\n' "$OUT" > "$ROOT/qc/popgen/admixture_22/LATEST_RUN"
echo "Completed ADMIXTURE input preparation: $OUT"
echo "Metrics: $METRICS"
