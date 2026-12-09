#!/usr/bin/env bash
#SBATCH --job-name=admx22_ldfix
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/ldfix_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/ldfix_%j.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
OUT=$(cat "$ROOT/qc/popgen/admixture_22/LATEST_RUN")
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"

module purge
module load gnu/14.2.0
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }

for branch in adapterremoval current_fastp fastp_merge; do
    RAW="$OUT/plink/${branch}.qc"
    UNIQUE="$OUT/plink/${branch}.qc.uniqueid"
    LD="$OUT/plink/${branch}.uniqueid.ld"
    PRUNED="$OUT/plink/${branch}.ldpruned.uniqueid"

    [[ -s "$RAW.bed" && -s "$RAW.bim" && -s "$RAW.fam" ]] || {
        echo "Missing input PLINK files: $RAW" >&2
        exit 2
    }

    "$PLINK" --bfile "$RAW" --chr-set 27 \
        --set-missing-var-ids '@:#:$1:$2' \
        --memory 40000 --make-bed --out "$UNIQUE"

    "$PLINK" --bfile "$UNIQUE" --chr-set 27 \
        --memory 40000 --indep-pairwise 50 5 0.2 --out "$LD"

    "$PLINK" --bfile "$UNIQUE" --chr-set 27 \
        --memory 40000 --extract "$LD.prune.in" \
        --make-bed --out "$PRUNED"

    printf '%s\t' "$branch"
    printf 'QC=%s prune.in=%s final=%s samples=%s\n' \
        "$(wc -l < "$UNIQUE.bim")" \
        "$(wc -l < "$LD.prune.in")" \
        "$(wc -l < "$PRUNED.bim")" \
        "$(wc -l < "$PRUNED.fam")"
done
