#!/usr/bin/env bash
#SBATCH --job-name=ds5_roh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampled_roh/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_downsampled_roh/finalize_%j.err
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${JOINT_DS_ROH_RUN:?Set JOINT_DS_ROH_RUN}"
FULL_RUN="${FULL_DEPTH_ROH_RUN:?Set FULL_DEPTH_ROH_RUN}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
module purge
module load gnu/14.2.0
module load bcftools/1.17
[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 2; }
mkdir -p "$RUN/work" "$RUN/roh" "$RUN/plink"

map="$RUN/work/chr_rename.tsv"
for chr in $(seq 1 27); do printf 'chr%s\t%s\n' "$chr" "$chr"; done > "$map"
regions=$(seq -s, -f 'chr%g' 1 27)
branches=(adapterremoval fastp_merge)
for branch in "${branches[@]}"; do
  list="$RUN/work/${branch}.bcf.list"
  : > "$list"
  for chr in $(seq 1 27); do
    bcf="$RUN/calls/$branch/chr$chr/${branch}.chr${chr}.bcf"
    [[ -s "$bcf" && -s "$bcf.csi" ]] || { echo "Missing call BCF/index: $bcf" >&2; exit 2; }
    printf '%s\n' "$bcf" >> "$list"
  done
  raw="$RUN/work/${branch}.joint.raw.bcf"
  autos_tmp="$RUN/work/${branch}.autosomes.partial.bcf"
  named_tmp="$RUN/work/${branch}.autosomes.named.partial.bcf"
  autos="$RUN/work/${branch}.autosomes.bcf"
  bcftools concat --threads "$SLURM_CPUS_PER_TASK" --file-list "$list" --output-type b --output "$raw"
  bcftools index --force "$raw"
  bcftools view --regions "$regions" --min-alleles 2 --max-alleles 2 --types snps \
    --output-type u "$raw" \
    | bcftools annotate --rename-chrs "$map" --output-type b --output "$autos_tmp"
  bcftools index --force "$autos_tmp"
  header="$RUN/work/${branch}.autosomes.header"
  bcftools view --header-only "$autos_tmp" | awk '
    /^##contig=/ {
      if ($0 !~ /^##contig=<ID=([1-9]|1[0-9]|2[0-7])([,>])/) next
    }
    { print }
  ' > "$header"
  bcftools reheader --header "$header" --output "$named_tmp" "$autos_tmp"
  bcftools index --force "$named_tmp"
  mv "$named_tmp" "$autos"
  mv "$named_tmp.csi" "$autos.csi"
  [[ $(bcftools query --list-samples "$autos" | wc -l) -eq 22 ]] || { echo "Expected 22 samples in $autos" >&2; exit 2; }
  bcftools index -s "$autos" | awk '$1 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}' || {
    echo "Unexpected non-autosomal contigs in $autos" >&2; exit 2;
  }

  prefix="$RUN/roh/$branch/roh"
  mkdir -p "$(dirname "$prefix")"
  "$PLINK" --bcf "$autos" --chr-set 27 --allow-extra-chr --double-id --memory 40000 \
    --homozyg --homozyg-kb 1000 --homozyg-snp 100 --homozyg-density 50 \
    --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-threshold 0.05 \
    --homozyg-window-het 3 --homozyg-window-missing 20 --out "$prefix"
  [[ -s "$prefix.hom.indiv" && -s "$prefix.hom" ]] || { echo "Missing PLINK ROH reports for $branch" >&2; exit 2; }
done

python3 - "$RUN" "$FULL_RUN" <<'PY'
import csv, os, sys

run, full_run = sys.argv[1:]
selected = ["DS1506", "KR0027", "LO3503", "NA5205", "QE0870"]
branches = ["adapterremoval", "fastp_merge"]
denominator_kb = 2663685.809

def read_indiv(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if not f or f[0].upper() == "FID":
                continue
            try:
                rows[f[1]] = (int(float(f[3])), float(f[4]))
            except (ValueError, IndexError):
                continue
    return rows

out = os.path.join(run, "downsampled_roh_vs_full_depth.tsv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["branch", "sample", "downsampled_ROH_segments", "downsampled_total_ROH_kb",
                "downsampled_FROH_pct", "full_depth_ROH_segments", "full_depth_total_ROH_kb",
                "full_depth_FROH_pct", "delta_FROH_percentage_points"])
    for branch in branches:
        down = read_indiv(os.path.join(run, "roh", branch, "roh.hom.indiv"))
        full = read_indiv(os.path.join(full_run, "roh", branch, "L1000_S100_H3_M20", "roh.hom.indiv"))
        for sample in selected:
            dn, dkb = down.get(sample, (0, 0.0))
            fn, fkb = full.get(sample, (0, 0.0))
            dfroh = 100.0 * dkb / denominator_kb
            ffroh = 100.0 * fkb / denominator_kb
            w.writerow([branch, sample, dn, f"{dkb:.3f}", f"{dfroh:.6f}", fn,
                        f"{fkb:.3f}", f"{ffroh:.6f}", f"{dfroh-ffroh:.6f}"])
print(out)
PY
echo "PASS: downsampled ROH completed for selected five samples in both branches."
echo "Baseline PLINK settings: L1000/S100/H3/M20; full-depth comparison: $FULL_RUN"
