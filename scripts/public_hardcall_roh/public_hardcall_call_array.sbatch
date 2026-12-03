#!/usr/bin/env bash
# Public Pečnerová full-depth hard-call calling: 5 branch/read-type strata x 27 autosomes.
#SBATCH --job-name=pub_hardcall
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=36:00:00
#SBATCH --array=1-135%6
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/public_hardcall/%x_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/public_hardcall/%x_%A_%a.err

set -euo pipefail
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
BAM_ROOT="${BAM_ROOT:-$ROOT/mapping/sensitivity/public_roh/full_depth/deduplicated/pecnerova}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
RUN_DIR="${RUN_DIR:?Set RUN_DIR with the submit script}"
SAMPLES_FILE="${SAMPLES_FILE:-$RUN_DIR/public_samples.txt}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?Must run as a Slurm array task}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

module purge
module load gnu/14.2.0
module load samtools/1.17
module load bcftools/1.17

branches=(adapterremoval adapterremoval current_fastp fastp_merge fastp_merge)
read_types=(paired collapsed paired merged paired)
stratum_index=$(( (TASK_ID - 1) / 27 ))
chromosome_number=$(( (TASK_ID - 1) % 27 + 1 ))
if (( stratum_index < 0 || stratum_index >= ${#branches[@]} )); then
    echo "ERROR: task ID outside 1-135: $TASK_ID" >&2
    exit 2
fi
BRANCH="${branches[$stratum_index]}"
READ_TYPE="${read_types[$stratum_index]}"
STRATUM="${BRANCH}_${READ_TYPE}"
CHROMOSOME="chr${chromosome_number}"
TASK_DIR="$RUN_DIR/calls/$STRATUM/chromosomes"
RG_MAP="$TASK_DIR/${CHROMOSOME}.read_groups.tsv"
OUTPUT="$TASK_DIR/${CHROMOSOME}.snps.bcf"
PARTIAL="$OUTPUT.partial.${SLURM_JOB_ID}_${TASK_ID}"

if [[ ! -s "$REF" || ! -s "$REF.fai" ]]; then
    echo "ERROR: missing reference or FASTA index: $REF" >&2
    exit 2
fi
if [[ ! -s "$SAMPLES_FILE" ]]; then
    echo "ERROR: missing sample list: $SAMPLES_FILE" >&2
    exit 2
fi
mapfile -t samples < "$SAMPLES_FILE"
if (( ${#samples[@]} != 14 )); then
    echo "ERROR: expected 14 public samples; found ${#samples[@]}" >&2
    exit 2
fi

mkdir -p "$TASK_DIR"
bams=()
: > "$RG_MAP"
for sample in "${samples[@]}"; do
    bam="$BAM_ROOT/$BRANCH/$sample/${sample}.${READ_TYPE}.Library1.dedup.bam"
    if [[ ! -s "$bam" || ! -s "$bam.bai" ]]; then
        echo "ERROR: missing BAM or index: $bam" >&2
        exit 2
    fi
    samtools quickcheck "$bam"
    bams+=("$bam")
    while IFS= read -r rg_line; do
        [[ "$rg_line" == @RG$'\t'* ]] || continue
        rg_id=$(awk -F '\t' '{for (i=2; i<=NF; i++) if ($i ~ /^ID:/) {sub(/^ID:/, "", $i); print $i; exit}}' <<< "$rg_line")
        if [[ -z "$rg_id" ]]; then
            echo "ERROR: read group without ID in $bam: $rg_line" >&2
            exit 2
        fi
        printf '%s\t%s\t%s\n' "$rg_id" "$bam" "$sample" >> "$RG_MAP"
    done < <(samtools view -H "$bam" | awk '$1 == "@RG"')
done

if [[ ! -s "$RG_MAP" ]]; then
    echo "ERROR: no read groups found for $STRATUM" >&2
    exit 2
fi
if [[ -e "$OUTPUT" || -e "$OUTPUT.csi" ]]; then
    echo "ERROR: refusing to overwrite existing BCF: $OUTPUT" >&2
    exit 3
fi
trap 'rm -f -- "$PARTIAL" "$PARTIAL.csi"' EXIT

echo "Job ID: $SLURM_JOB_ID; task: $TASK_ID/135"
echo "Stratum: $STRATUM; chromosome: $CHROMOSOME; samples: ${#samples[@]}"
echo "Reference: $REF"
bcftools --version | head -n 1
samtools --version | head -n 1

bcftools mpileup \
    --threads "$THREADS" \
    --fasta-ref "$REF" \
    --regions "$CHROMOSOME" \
    --min-MQ 30 \
    --min-BQ 25 \
    --per-sample-mF \
    --annotate FORMAT/DP,FORMAT/AD \
    --read-groups "$RG_MAP" \
    --output-type u \
    "${bams[@]}" \
| bcftools call --threads "$THREADS" --multiallelic-caller --variants-only --output-type u \
| bcftools view --threads "$THREADS" --types snps --min-alleles 2 --max-alleles 2 --output-type b --output "$PARTIAL"

bcftools index --force "$PARTIAL"
mv -- "$PARTIAL" "$OUTPUT"
mv -- "$PARTIAL.csi" "$OUTPUT.csi"
trap - EXIT
echo "Completed: $OUTPUT"
echo "Records: $(bcftools index --nrecords "$OUTPUT")"
echo "Samples: $(bcftools query --list-samples "$OUTPUT" | paste -sd ',' -)"
