#!/usr/bin/env bash
#SBATCH --job-name=roh22_imp
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --array=1-54%6
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_angsd_beagle_roh/array_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_angsd_beagle_roh/array_%A_%a.err

set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${GLROH_RUN:?Submit with submit_angsd_beagle_plink_full_depth.sh}"
ANGSD="${ANGSD:-$ROOT/software/imputation_22/angsd/angsd}"
BEAGLE="${BEAGLE:-$ROOT/software/imputation_22/beagle_3.3.2.jar}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

module purge
module load gnu/14.2.0
module load java/1.8.0_131

[[ -x "$ANGSD" ]] || { echo "Missing ANGSD executable: $ANGSD" >&2; exit 2; }
[[ -s "$BEAGLE" ]] || { echo "Missing Beagle jar: $BEAGLE" >&2; exit 2; }
[[ -s "$REF" ]] || { echo "Missing reference FASTA: $REF" >&2; exit 2; }

TASK=$((SLURM_ARRAY_TASK_ID - 1))
PANEL=$((TASK / 27))
CHR=$((TASK % 27 + 1))
BRANCHES=(adapterremoval fastp_merge)
BRANCH="${BRANCHES[$PANEL]}"
BAMLIST="$RUN/lists/${BRANCH}.bamlist"
PREFIX="$RUN/angsd/${BRANCH}/chr${CHR}/calls"
OUT="$RUN/beagle/${BRANCH}/chr${CHR}"
GLF="${PREFIX}.beagle.gz"
GPROBS="${OUT}/imputed.calls.beagle.gz.gprobs.gz"
R2="${OUT}/imputed.calls.beagle.gz.r2"
PHASED="${OUT}/imputed.calls.beagle.gz.phased.gz"

[[ -s "$BAMLIST" ]] || { echo "Missing BAM list: $BAMLIST" >&2; exit 2; }
mkdir -p "$(dirname "$PREFIX")" "$OUT"
echo "Branch=$BRANCH chr${CHR}; full-depth joint BAMs; 22 samples"

# ANGSD genotype likelihoods (not hard calls), using the GATK GL model.
if [[ ! -s "$GLF" ]]; then
  "$ANGSD" \
    -bam "$BAMLIST" \
    -ref "$REF" \
    -r "chr${CHR}" \
    -GL 2 \
    -doMajorMinor 1 \
    -doMaf 2 \
    -SNP_pval 1e-6 \
    -minMaf 0.05 \
    -minMapQ 20 \
    -minQ 20 \
    -remove_bads 1 \
    -doGlf 2 \
    -nThreads "$THREADS" \
    -out "$PREFIX"
else
  echo "Reuse existing ANGSD GL: $GLF"
fi
[[ -s "$GLF" ]] || { echo "ANGSD GL output missing: $GLF" >&2; exit 1; }

# Beagle 3.3.2 imputes and phases these GLs. No `missing=` argument is valid
# with genotype-likelihood input.
if [[ ! -s "$GPROBS" || ! -s "$R2" || ! -s "$PHASED" ]]; then
  java -Xmx40g -jar "$BEAGLE" like="$GLF" out="${OUT}/imputed"
else
  echo "Reuse complete Beagle outputs: $OUT"
fi
[[ -s "$GPROBS" && -s "$R2" && -s "$PHASED" ]] || {
  echo "Beagle output missing/incomplete for $BRANCH chr${CHR}" >&2
  exit 1
}
echo "DONE $BRANCH chr${CHR}"
