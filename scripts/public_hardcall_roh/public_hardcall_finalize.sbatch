#!/usr/bin/env bash
# Merge chromosome calls, retain/rename chr1-27, and run full-depth hard-call ROH.
#SBATCH --job-name=pub_hardcall_roh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=18:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/public_hardcall/final_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/public_hardcall/final_%j.err

set -euo pipefail
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN_DIR="${RUN_DIR:?Set RUN_DIR with the submit script}"
SAMPLES_FILE="${SAMPLES_FILE:-$RUN_DIR/public_samples.txt}"
PLINK_BIN="${PLINK_BIN:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
AUTOSOME_KB="2663685.809"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

module purge
module load gnu/14.2.0
module load bcftools/1.17
module load python/3.12.4

if [[ ! -x "$PLINK_BIN" ]]; then
    echo "ERROR: PLINK executable missing: $PLINK_BIN" >&2
    exit 127
fi
mapfile -t samples < "$SAMPLES_FILE"
if (( ${#samples[@]} != 14 )); then
    echo "ERROR: expected 14 public samples in $SAMPLES_FILE" >&2
    exit 2
fi

branches=(adapterremoval adapterremoval current_fastp fastp_merge fastp_merge)
read_types=(paired collapsed paired merged paired)
strata=(adapterremoval_paired adapterremoval_collapsed current_fastp_paired fastp_merge_merged fastp_merge_paired)
MAP="$RUN_DIR/chr_rename.tsv"
AUTOSOMES=""
: > "$MAP"
for chr in $(seq 1 27); do
    printf 'chr%s\t%s\n' "$chr" "$chr" >> "$MAP"
    if [[ -n "$AUTOSOMES" ]]; then AUTOSOMES+=","; fi
    AUTOSOMES+="chr${chr}"
done

for i in "${!strata[@]}"; do
    stratum="${strata[$i]}"
    chr_dir="$RUN_DIR/calls/$stratum/chromosomes"
    list="$RUN_DIR/calls/$stratum/chromosomes.list"
    merged="$RUN_DIR/calls/$stratum/${stratum}.all_autosomes.bcf"
    autosome_bcf="$RUN_DIR/calls/$stratum/${stratum}.autosomes_renamed.bcf"
    plink_prefix="$RUN_DIR/roh/$stratum/roh"

    echo "===== Merge chromosome calls: $stratum ====="
    : > "$list"
    for chr in $(seq 1 27); do
        file="$chr_dir/chr${chr}.snps.bcf"
        if [[ ! -s "$file" || ! -s "$file.csi" ]]; then
            echo "ERROR: missing chromosome BCF or index: $file" >&2
            exit 2
        fi
        printf '%s\n' "$file" >> "$list"
    done
    if [[ ! -s "$merged" ]]; then
        bcftools concat --threads "$THREADS" --file-list "$list" --output-type b --output "$merged"
    else
        echo "REUSE existing merged BCF: $merged"
    fi
    [[ -s "$merged.csi" ]] || bcftools index --force "$merged"

    if [[ ! -s "$autosome_bcf" ]]; then
        echo "===== Keep autosomes and rename chromosome IDs: $stratum ====="
        bcftools view --threads "$THREADS" --targets "$AUTOSOMES" --output-type u "$merged" \
          | bcftools annotate --rename-chrs "$MAP" --output-type b --output "$autosome_bcf"
    else
        echo "REUSE existing autosome BCF: $autosome_bcf"
    fi
    [[ -s "$autosome_bcf.csi" ]] || bcftools index --force "$autosome_bcf"
    sample_count=$(bcftools query --list-samples "$autosome_bcf" | wc -l)
    if (( sample_count != 14 )); then
        echo "ERROR: expected 14 samples in $autosome_bcf, found $sample_count" >&2
        exit 2
    fi
    if ! bcftools query --format='%CHROM\n' "$autosome_bcf" | awk '$0 !~ /^([1-9]|1[0-9]|2[0-7])$/ {bad=1} END {exit bad}'; then
        echo "ERROR: non-autosomal chromosome records remain in $autosome_bcf" >&2
        exit 2
    fi

    mkdir -p "$(dirname "$plink_prefix")"
    echo "===== PLINK hard-call ROH: $stratum ====="
    "$PLINK_BIN" \
      --bcf "$autosome_bcf" \
      --chr-set 27 \
      --allow-extra-chr \
      --double-id \
      --memory 48000 \
      --homozyg \
      --homozyg-kb 1000 \
      --homozyg-snp 100 \
      --homozyg-density 50 \
      --homozyg-gap 1000 \
      --homozyg-window-snp 50 \
      --homozyg-window-threshold 0.05 \
      --homozyg-window-het 3 \
      --homozyg-window-missing 20 \
      --out "$plink_prefix"
    if [[ ! -s "$plink_prefix.hom" || ! -s "$plink_prefix.hom.indiv" ]]; then
        echo "ERROR: PLINK did not create expected ROH files for $stratum" >&2
        exit 2
    fi
done

python3 - "$RUN_DIR" "$SAMPLES_FILE" "$AUTOSOME_KB" <<'PY'
import csv
import os
import statistics
import sys

run_dir, samples_path, autosome_kb = sys.argv[1:]
autosome_kb = float(autosome_kb)
with open(samples_path, encoding="utf-8") as handle:
    samples = [line.strip() for line in handle if line.strip()]
strata = [
    ("adapterremoval", "paired", "adapterremoval_paired"),
    ("adapterremoval", "collapsed", "adapterremoval_collapsed"),
    ("current_fastp", "paired", "current_fastp_paired"),
    ("fastp_merge", "merged", "fastp_merge_merged"),
    ("fastp_merge", "paired", "fastp_merge_paired"),
]
by_sample_path = os.path.join(run_dir, "public_hardcall_roh_by_sample.tsv")
summary_path = os.path.join(run_dir, "public_hardcall_roh_summary.tsv")
by_sample = []
summary = []

for branch, read_type, stratum in strata:
    indiv_path = os.path.join(run_dir, "roh", stratum, "roh.hom.indiv")
    observed = {}
    with open(indiv_path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0] == "FID" or len(fields) < 5:
                continue
            sample = fields[1]
            try:
                segments = int(float(fields[3]))
                total_kb = float(fields[4])
            except ValueError:
                continue
            observed[sample] = (segments, total_kb)

    values = []
    for sample in samples:
        segments, total_kb = observed.get(sample, (0, 0.0))
        froh_pct = 100.0 * total_kb / autosome_kb
        by_sample.append({
            "branch": branch,
            "read_type": read_type,
            "sample": sample,
            "ROH_segments": segments,
            "total_ROH_kb": f"{total_kb:.3f}",
            "FROH_pct": f"{froh_pct:.6f}",
        })
        values.append((segments, total_kb, froh_pct))
    f_roh = [v[2] for v in values]
    summary.append({
        "branch": branch,
        "read_type": read_type,
        "n_samples": len(samples),
        "individuals_with_ROH": sum(v[0] > 0 for v in values),
        "mean_ROH_segments": f"{statistics.mean(v[0] for v in values):.4f}",
        "mean_total_ROH_kb": f"{statistics.mean(v[1] for v in values):.3f}",
        "mean_FROH_pct": f"{statistics.mean(f_roh):.6f}",
        "median_FROH_pct": f"{statistics.median(f_roh):.6f}",
    })

with open(by_sample_path, "w", newline="", encoding="utf-8") as handle:
    fields = ["branch", "read_type", "sample", "ROH_segments", "total_ROH_kb", "FROH_pct"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(by_sample)
with open(summary_path, "w", newline="", encoding="utf-8") as handle:
    fields = ["branch", "read_type", "n_samples", "individuals_with_ROH", "mean_ROH_segments", "mean_total_ROH_kb", "mean_FROH_pct", "median_FROH_pct"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(summary)
print(f"Per-sample ROH summary: {by_sample_path}")
print(f"Stratum ROH summary: {summary_path}")
PY

echo "Completed full-depth public hard-call ROH analysis: $RUN_DIR"
