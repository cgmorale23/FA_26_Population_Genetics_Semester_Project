#!/usr/bin/env bash
#SBATCH --job-name=roh22_plink
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_angsd_beagle_roh/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_angsd_beagle_roh/finalize_%j.err

set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${GLROH_RUN:?Missing GLROH_RUN}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_angsd_beagle_roh}"
N_SAMPLES=22
GENOME_BP=2663685809

module purge
module load gnu/14.2.0
module load python/3.12.4
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }
[[ -s "$SCRIPT_DIR/beagle_gprobs_to_tped.py" ]] || {
  echo "Missing converter: $SCRIPT_DIR/beagle_gprobs_to_tped.py" >&2; exit 2;
}

mkdir -p "$RUN/work" "$RUN/plink" "$RUN/roh"
BRANCHES=(adapterremoval fastp_merge)
SAMPLES=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798 Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)

printf 'branch\tchromosome\tsites\n' > "$RUN/site_filter_metrics.tsv"
for branch in "${BRANCHES[@]}"; do
  combined="$RUN/work/${branch}.tped"
  : > "$combined"
  for chr in $(seq 1 27); do
    prefix="$RUN/beagle/${branch}/chr${chr}/imputed"
    gprobs="${prefix}.calls.beagle.gz.gprobs.gz"
    tped="$RUN/work/${branch}.chr${chr}.tped"
    [[ -s "$gprobs" ]] || { echo "Missing Beagle gprobs: $gprobs" >&2; exit 1; }
    python3 "$SCRIPT_DIR/beagle_gprobs_to_tped.py" "$gprobs" "$N_SAMPLES" "$tped" \
      | awk -v b="$branch" -v c="$chr" -F'\t' '{print b"\t"c"\t"$3}' >> "$RUN/site_filter_metrics.tsv"
    [[ -s "$tped" ]] || { echo "No filtered TPED rows: $tped" >&2; exit 1; }
    cat "$tped" >> "$combined"
  done

  tfam="$RUN/work/${branch}.tfam"
  : > "$tfam"
  for s in "${SAMPLES[@]}"; do printf '%s\t%s\t0\t0\t0\t-9\n' "$s" "$s" >> "$tfam"; done
  [[ "$(wc -l < "$combined")" -gt 0 ]] || { echo "Empty combined TPED: $combined" >&2; exit 1; }

  out="$RUN/roh/${branch}/plink_default"
  mkdir -p "$(dirname "$out")"
  "$PLINK" \
    --tfile "$RUN/work/${branch}" \
    --chr-set 27 \
    --allow-extra-chr \
    --double-id \
    --memory 40000 \
    --homozyg \
    --homozyg-kb 1000 \
    --homozyg-snp 100 \
    --homozyg-density 50 \
    --homozyg-gap 1000 \
    --homozyg-window-snp 50 \
    --homozyg-window-threshold 0.05 \
    --homozyg-window-het 3 \
    --homozyg-window-missing 20 \
    --out "$out"
  [[ -s "$out.hom" && -s "$out.hom.indiv" ]] || { echo "Missing PLINK ROH report: $out" >&2; exit 1; }
done

python3 - "$RUN" "$GENOME_BP" <<'PY'
import csv, glob, os, sys
run, genome_bp = sys.argv[1], float(sys.argv[2])
out = os.path.join(run, "roh_by_sample.tsv")
with open(out, "w", newline="") as dst:
    w = csv.writer(dst, delimiter="\t")
    w.writerow(["branch", "sample", "ROH_segments", "total_ROH_kb", "FROH_pct"])
    for indiv in sorted(glob.glob(os.path.join(run, "roh", "*", "plink_default.hom.indiv"))):
        branch = os.path.basename(os.path.dirname(indiv))
        rows = {}
        with open(indiv) as src:
            for line in src:
                f = line.split()
                if not f or f[0].upper() == "FID":
                    continue
                try:
                    rows[f[1]] = (int(f[3]), float(f[4]))
                except (ValueError, IndexError):
                    continue
        for sample in ["DS1506", "DS1507", "KR0027", "KR0068", "KR0116", "KR0138", "LO3503", "LO3505", "NA5205", "NA5206", "NA5207", "NA5208", "QE0870", "QE2798", "Zambia01", "Zambia02", "Zambia03", "Zambia04", "Zambia05", "Zambia06", "Zambia07", "Zambia08"]:
            n, kb = rows.get(sample, (0, 0.0))
            froh = 100.0 * (kb * 1000.0) / genome_bp
            w.writerow([branch, sample, n, f"{kb:.3f}", f"{froh:.6f}"])
print(out)
PY

echo "Completed full-depth ANGSD-GL -> Beagle -> PLINK ROH for both joint branches: $RUN"
echo "ROH summary: $RUN/roh_by_sample.tsv"
