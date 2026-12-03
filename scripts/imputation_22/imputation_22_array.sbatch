#!/usr/bin/env bash
#SBATCH --job-name=imp22
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/angsd_beagle_%A_%a.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/angsd_beagle_%A_%a.err
set -euo pipefail

ROOT="${IMP22_ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${IMP22_RUN:?IMP22_RUN not set}"
TOOLS="$ROOT/software/imputation_22"
ANGSD="$TOOLS/angsd/angsd"
BEAGLE="$TOOLS/beagle_3.3.2.jar"
REF="$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa"
PYTHON="python3"
module purge
module load gnu/14.2.0
module load java/1.8.0_131
[[ -x "$ANGSD" && -s "$BEAGLE" && -s "$REF" ]] || { echo "Missing ANGSD/Beagle/reference" >&2; exit 1; }

TASK=$((SLURM_ARRAY_TASK_ID - 1))
PANEL=$((TASK / 27))
CHR=$((TASK % 27 + 1))
STRATA=(adapterremoval_paired adapterremoval_collapsed current_fastp_paired fastp_merge_merged fastp_merge_paired)
STRATUM="${STRATA[$PANEL]}"
LIST="$RUN/lists/${STRATUM}.bamlist"
PREFIX="$RUN/angsd/${STRATUM}/chr${CHR}/calls"
OUT="$RUN/beagle/${STRATUM}/chr${CHR}"
mkdir -p "$(dirname "$PREFIX")" "$OUT"
[[ -s "$LIST" ]] || { echo "Missing BAM list: $LIST" >&2; exit 1; }

echo "Panel=$STRATUM chromosome=chr${CHR}"
GLF="${PREFIX}.beagle.gz"
if [[ -s "$GLF" ]]; then
  echo "REUSE existing ANGSD GLF: $GLF"
else
  "$ANGSD" -bam "$LIST" -ref "$REF" -r "chr${CHR}" \
    -GL 2 -doMajorMinor 1 -doMaf 2 -SNP_pval 1e-6 -minMaf 0.05 \
    -minMapQ 20 -minQ 20 -remove_bads 1 -doGlf 2 -nThreads "$SLURM_CPUS_PER_TASK" \
    -out "$PREFIX"
fi

[[ -s "$GLF" ]] || { echo "ANGSD did not create $GLF" >&2; exit 1; }
GPROBS="${OUT}/imputed.calls.beagle.gz.gprobs.gz"
PHASED="${OUT}/imputed.calls.beagle.gz.phased.gz"
R2="${OUT}/imputed.calls.beagle.gz.r2"

if [[ ! -s "$GPROBS" || ! -s "$R2" || ! -s "$PHASED" ]]; then
  java -Xmx40g -jar "$BEAGLE" like="$GLF" out="${OUT}/imputed"
fi

[[ -s "$GPROBS" && -s "$R2" && -s "$PHASED" ]] || {
  echo "Beagle output incomplete for $STRATUM chr${CHR}" >&2
  exit 1
}
echo "DONE panel=$STRATUM chr${CHR}"
