#!/usr/bin/env bash
#SBATCH --job-name=fpmerge_pair_post
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/genotype_fastp_merge_paired_only_post_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/genotype_fastp_merge_paired_only_post_%j.err

set -euo pipefail

module purge
module load gnu/14.2.0
module load bcftools/1.17

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
RUN_DIR="${RUN_DIR:?Set RUN_DIR when submitting this job}"
PLINK_BIN="${PLINK_BIN:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"

BRANCH_DIR="$RUN_DIR/fastp_merge_paired_only"
CHROM_DIR="$BRANCH_DIR/chromosomes"
LIST="$BRANCH_DIR/chromosomes.list"
BCF="$BRANCH_DIR/zambia_fastp_merge_paired_only.raw_biallelic_snps.bcf"
PARTIAL="$BCF.partial.$$"
STATS="$BRANCH_DIR/zambia_fastp_merge_paired_only.raw_biallelic_snps.stats.txt"
PREFIX="$BRANCH_DIR/zambia_fastp_merge_paired_only"
RENAMED="$BRANCH_DIR/zambia_fastp_merge_paired_only.autosomes.bcf"
CHR_MAP="$BRANCH_DIR/chr_rename.tsv"
AUTOSOME_TARGETS=""

if [[ ! -s "$REF.fai" ]]; then
    echo "ERROR: missing reference index: $REF.fai" >&2
    exit 2
fi

if [[ ! -x "$PLINK_BIN" ]]; then
    echo "ERROR: missing PLINK executable: $PLINK_BIN" >&2
    exit 2
fi

if [[ -e "$BCF" || -e "$BCF.csi" ]]; then
    echo "ERROR: refusing to overwrite existing BCF: $BCF" >&2
    exit 3
fi

mkdir -p "$BRANCH_DIR"
: > "$LIST"
: > "$CHR_MAP"

for chr_number in $(seq 1 27); do
    chromosome="chr${chr_number}"
    input="$CHROM_DIR/${chromosome}.snps.bcf"

    if [[ ! -s "$input" || ! -s "$input.csi" ]]; then
        echo "ERROR: missing chromosome BCF or index: $input" >&2
        exit 2
    fi

    printf '%s\n' "$input" >> "$LIST"
    printf '%s\t%s\n' "$chromosome" "$chr_number" >> "$CHR_MAP"

    if [[ -n "$AUTOSOME_TARGETS" ]]; then
        AUTOSOME_TARGETS+=","
    fi
    AUTOSOME_TARGETS+="$chromosome"
done

trap 'rm -f -- "$PARTIAL" "$PARTIAL.csi"' EXIT
bcftools concat --file-list "$LIST" --output-type b --output "$PARTIAL"
bcftools index --force "$PARTIAL"
mv -- "$PARTIAL" "$BCF"
mv -- "$PARTIAL.csi" "$BCF.csi"
trap - EXIT

mapfile -t samples < <(bcftools query --list-samples "$BCF")
if [[ "${#samples[@]}" -ne 8 ]]; then
    echo "ERROR: expected 8 samples, found ${#samples[@]}" >&2
    exit 4
fi

bcftools stats "$BCF" > "$STATS"

echo "===== Restrict to autosomes and rename ====="
bcftools view -t "$AUTOSOME_TARGETS" -Ou "$BCF" \
| bcftools annotate --rename-chrs "$CHR_MAP" -Ob -o "$RENAMED" -

echo "===== Convert BCF to PLINK binary ====="
/usr/bin/time -f "PLINK conversion elapsed: %e seconds" \
    "$PLINK_BIN" --bcf "$RENAMED" \
    --allow-extra-chr \
    --chr-set 27 \
    --double-id \
    --memory 12000 \
    --make-bed \
    --out "$PREFIX"

if ! awk '
    $1 !~ /^([1-9]|1[0-9]|2[0-7])$/ {
        print "ERROR: non-autosomal chromosome in BIM: " $1
        bad = 1
    }
    END { exit bad }
' "$PREFIX.bim"; then
    echo "ERROR: stopping before ROH because BIM contains non-autosomal records." >&2
    exit 4
fi

echo "===== Run baseline ROH ====="
/usr/bin/time -f "PLINK ROH elapsed: %e seconds" \
    "$PLINK_BIN" --bfile "$PREFIX" \
    --chr-set 27 \
    --memory 12000 \
    --homozyg \
    --homozyg-window-het 3 \
    --homozyg-window-missing 20 \
    --out "$PREFIX.roh"

printf 'branch\tsample\tROH_segments\ttotal_ROH_kb\tFROH_pct\n' \
    > "$BRANCH_DIR/roh_by_sample.tsv"

awk '
    NR == 1 { next }
    NF >= 6 {
        printf "fastp_merge_paired_only\t%s\t%d\t%.2f\t%.6f\n", \
            $2, $4, $5, ($5 / 2663685.809 * 100)
    }
' "$PREFIX.roh.hom.indiv" >> "$BRANCH_DIR/roh_by_sample.tsv"

rm -f "$RENAMED"

echo "BCF: $BCF"
echo "Stats: $STATS"
echo "ROH output: $PREFIX.roh.hom"
echo "Per-sample summary: $BRANCH_DIR/roh_by_sample.tsv"
