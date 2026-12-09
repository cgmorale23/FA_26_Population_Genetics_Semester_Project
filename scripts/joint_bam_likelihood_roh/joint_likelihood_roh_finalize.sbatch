#!/usr/bin/env bash
#SBATCH --job-name=joint_gl_roh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_likelihood_roh/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_likelihood_roh/finalize_%j.err

set -euo pipefail
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_GL_RUN:?Set JOINT_GL_RUN to the completed joint ANGSD/Beagle run}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_likelihood_roh}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
module purge
module load gnu/14.2.0
module load python/3.12.4
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }

branches=(adapterremoval fastp_merge)
JOB_TAG="${SLURM_JOB_ID:-manual}"
OUT="${JOINT_GL_ROH_OUT:-$RUN/roh_joint_readtype_equivalent/$JOB_TAG}"
WORK="$OUT/work"
mkdir -p "$WORK" "$OUT/roh"

for branch in "${branches[@]}"; do
  echo "===== Joint GL-informed Beagle ROH: $branch ====="
  bamlist="$RUN/lists/$branch.bamlist"
  [[ -s "$bamlist" ]] || { echo "Missing sample-order BAM list: $bamlist" >&2; exit 2; }

  tped="$WORK/$branch.tped"
  tfam="$WORK/$branch.tfam"
  : > "$tped"
  for chr in $(seq 1 27); do
    prefix="$RUN/beagle/$branch/chr$chr/imputed"
    gprobs="${prefix}.calls.beagle.gz.gprobs.gz"
    r2="${prefix}.calls.beagle.gz.r2"
    chr_tped="$WORK/$branch.chr$chr.tped"
    [[ -s "$gprobs" && -s "$r2" ]] || {
      echo "Missing Beagle gprobs/R2: $branch chr$chr" >&2
      exit 2
    }
    python3 "$SCRIPT_DIR/beagle22_to_tped.py" "$gprobs" "$r2" "$bamlist" "$chr_tped"
    cat "$chr_tped" >> "$tped"
  done

  : > "$tfam"
  while IFS= read -r bam; do
    [[ -n "$bam" ]] || continue
    sample="$(basename "$bam" | cut -d. -f1)"
    printf '%s\t%s\t0\t0\t0\t-9\n' "$sample" "$sample" >> "$tfam"
  done < "$bamlist"
  [[ "$(wc -l < "$tfam")" -eq 22 ]] || {
    echo "Expected 22 TFAM samples for $branch" >&2
    exit 2
  }
  [[ -s "$tped" ]] || { echo "Empty TPED for $branch" >&2; exit 2; }

  out_prefix="$OUT/roh/$branch/roh"
  mkdir -p "$(dirname "$out_prefix")"
  "$PLINK" --tfile "$WORK/$branch" --chr-set 27 --allow-extra-chr --double-id \
    --memory 24000 --homozyg --homozyg-kb 1000 --homozyg-snp 100 \
    --homozyg-density 50 --homozyg-gap 1000 --homozyg-window-snp 50 \
    --homozyg-window-threshold 0.05 --homozyg-window-het 3 \
    --homozyg-window-missing 20 --out "$out_prefix"
  [[ -s "$out_prefix.hom.indiv" && -s "$out_prefix.hom" ]] || {
    echo "Missing PLINK ROH reports for $branch" >&2
    exit 2
  }
done

python3 - "$OUT" <<'PY'
import csv, glob, os, sys
out = sys.argv[1]
autosome_kb = 2663685.809
summary = os.path.join(out, "roh_by_sample.tsv")
reports = sorted(glob.glob(os.path.join(out, "roh", "*", "roh.hom.indiv")))
if len(reports) != 2:
    raise SystemExit(f"Expected two branch reports; found {len(reports)}")
with open(summary, "w", newline="", encoding="utf-8") as dst:
    writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
    writer.writerow(["branch", "sample", "ROH_segments", "total_ROH_kb", "FROH_pct"])
    for path in reports:
        branch = os.path.basename(os.path.dirname(path))
        rows = {}
        with open(path, encoding="utf-8") as src:
            for line in src:
                f = line.split()
                if not f or f[0] == "FID":
                    continue
                try:
                    rows[f[1]] = (int(f[3]), float(f[4]))
                except (ValueError, IndexError):
                    continue
        if len(rows) != 22:
            raise SystemExit(f"{branch}: expected 22 samples, found {len(rows)}")
        for sample, (segments, kb) in sorted(rows.items()):
            writer.writerow([branch, sample, segments, f"{kb:.2f}", f"{100*kb/autosome_kb:.6f}"])
print(summary)
PY
echo "Completed read-type-equivalent joint GL-informed ROH: $OUT"
