#!/usr/bin/env bash
#SBATCH --job-name=imp22_pubroh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/public_finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/public_finalize_%j.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
RUN="${IMP22_RUN:?Pass IMP22_RUN pointing to the completed imputation run}"
SCRIPT_DIR="$ROOT/slurm/scripts/imputation_22"
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"

module purge
module load gnu/14.2.0
module load python/3.12.4

[[ -x "$PLINK" ]] || { echo "ERROR: PLINK missing: $PLINK" >&2; exit 2; }

JOB_TAG="${SLURM_JOB_ID:-manual}"
OUT="$RUN/public_imputed_roh/$JOB_TAG"
WORK="$OUT/work"
mkdir -p "$WORK" "$OUT/roh"

STRATA=(
  adapterremoval_paired
  adapterremoval_collapsed
  current_fastp_paired
  fastp_merge_merged
  fastp_merge_paired
)
PUBLIC=(
  DS1506 DS1507 KR0027 KR0068 KR0116 KR0138
  LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798
)

for panel in "${STRATA[@]}"; do
    echo "===== Public-sample ROH: $panel ====="
    panel_tped="$WORK/${panel}.tped"
    panel_tfam="$WORK/${panel}.tfam"
    : > "$panel_tped"

    bamlist="$RUN/lists/${panel}.bamlist"
    [[ -s "$bamlist" ]] || { echo "ERROR: missing $bamlist" >&2; exit 2; }

    for chr in $(seq 1 27); do
        prefix="$RUN/beagle/${panel}/chr${chr}/imputed"
        gprobs="${prefix}.calls.beagle.gz.gprobs.gz"
        r2="${prefix}.calls.beagle.gz.r2"
        chr_tped="$WORK/${panel}.chr${chr}.tped"

        [[ -s "$gprobs" && -s "$r2" ]] || {
            echo "ERROR: missing Beagle output for $panel chr${chr}" >&2
            exit 2
        }

        python3 "$SCRIPT_DIR/beagle_to_public_tped.py" \
            "$gprobs" "$r2" "$bamlist" "$chr_tped"
        cat "$chr_tped" >> "$panel_tped"
    done

    n_variants=$(wc -l < "$panel_tped")
    if (( n_variants == 0 )); then
        echo "ERROR: empty public TPED for $panel" >&2
        exit 2
    fi

    : > "$panel_tfam"
    for sample in "${PUBLIC[@]}"; do
        printf '%s\t%s\t0\t0\t0\t-9\n' "$sample" "$sample" >> "$panel_tfam"
    done

    out_prefix="$OUT/roh/$panel/roh"
    mkdir -p "$(dirname "$out_prefix")"

    "$PLINK" \
        --tfile "$WORK/${panel}" \
        --chr-set 27 \
        --double-id \
        --memory 24000 \
        --homozyg \
        --homozyg-kb 1000 \
        --homozyg-snp 100 \
        --homozyg-density 50 \
        --homozyg-gap 1000 \
        --homozyg-window-snp 50 \
        --homozyg-window-threshold 0.05 \
        --homozyg-window-het 3 \
        --homozyg-window-missing 20 \
        --out "$out_prefix"

    [[ -s "$out_prefix.hom.indiv" ]] || {
        echo "ERROR: missing individual ROH report: $out_prefix.hom.indiv" >&2
        exit 2
    }
done

python3 - "$OUT" <<'PY'
import csv
import glob
import os
import sys

out_dir = sys.argv[1]
summary = os.path.join(out_dir, "public_roh_by_sample.tsv")
autosome_kb = 2663685.809
expected = {
    "DS1506", "DS1507", "KR0027", "KR0068", "KR0116", "KR0138",
    "LO3503", "LO3505", "NA5205", "NA5206", "NA5207", "NA5208",
    "QE0870", "QE2798",
}

with open(summary, "w", newline="", encoding="utf-8") as dst:
    writer = csv.writer(dst, delimiter="\t")
    writer.writerow(["panel", "sample", "ROH_segments", "total_ROH_kb", "FROH_pct"])

    reports = sorted(glob.glob(os.path.join(out_dir, "roh", "*", "roh.hom.indiv")))
    if len(reports) != 5:
        raise SystemExit(f"Expected 5 panel reports; found {len(reports)}")

    for path in reports:
        panel = os.path.basename(os.path.dirname(path))
        rows = {}
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                fields = line.split()
                if not fields or fields[0] == "FID":
                    continue
                try:
                    rows[fields[1]] = (int(fields[3]), float(fields[4]))
                except (ValueError, IndexError):
                    continue

        if set(rows) != expected:
            raise SystemExit(
                f"{panel}: expected 14 samples, got {len(rows)}: {sorted(rows)}"
            )

        for sample in sorted(expected):
            segments, kb = rows[sample]
            writer.writerow([panel, sample, segments, f"{kb:.2f}",
                             f"{100*kb/autosome_kb:.6f}"])

print(summary)
PY

printf '%s\n' "$OUT" > "$RUN/LATEST_PUBLIC_ROH_RUN"
echo "Completed public-sample imputed ROH: $OUT"
