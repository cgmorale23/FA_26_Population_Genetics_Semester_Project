#!/usr/bin/env bash
#SBATCH --job-name=table1_joint_qc
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=08:00:00

set -euo pipefail

: "${INPUT_RUN:?Set INPUT_RUN}"
: "${OUT_RUN:?Set OUT_RUN}"
: "${REPO:?Set REPO}"

PLINK=/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink
PREFIX="$INPUT_RUN/plink/adapterremoval.branch_specific"
OLD_TABLE="$REPO/results/qc/table1_and_roh_diagnostics/sample_qc_table1.tsv"
QC="$OUT_RUN/adapterremoval_joint_qc"

for ext in bed bim fam; do
  [[ -s "$PREFIX.$ext" ]] || { echo "Missing $PREFIX.$ext" >&2; exit 2; }
done
[[ -s "$INPUT_RUN/source_full_depth_joint_call_run.txt" ]] || {
  echo "Missing joint-BAM call provenance" >&2; exit 2;
}
[[ -s "$OLD_TABLE" && -x "$PLINK" ]] || exit 2
[[ $(wc -l < "$PREFIX.fam") -eq 22 ]] || exit 2
[[ $(wc -l < "$PREFIX.bim") -eq 21264603 ]] || {
  echo "Unexpected SNP count; check input before calculating Table 1" >&2
  exit 2
}

"$PLINK" --bfile "$PREFIX" --chr-set 27 \
  --memory 24000 --threads 2 --missing --out "$QC"

python3 - "$OLD_TABLE" "$QC.imiss" "$PREFIX.bim" "$OUT_RUN/sample_qc_table1_joint_hardcall.tsv" <<'PY'
import csv
import sys

old_path, imiss_path, bim_path, out_path = sys.argv[1:]
with open(bim_path, encoding="utf-8") as handle:
    n_sites = sum(1 for _ in handle)

with open(imiss_path, encoding="utf-8") as handle:
    header = next(handle).split()
    assert header == ["FID", "IID", "MISS_PHENO", "N_MISS", "N_GENO", "F_MISS"], header
    calls = {}
    for line in handle:
        fid, iid, _, n_miss, n_geno, _ = line.split()
        assert fid == iid and iid not in calls
        assert int(n_geno) == n_sites
        calls[iid] = n_sites - int(n_miss)
assert len(calls) == 22, len(calls)

with open(old_path, newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
assert len(rows) == 22
assert {row["Sample ID"] for row in rows} == set(calls)

fields = list(rows[0])
with open(out_path, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        iid = row["Sample ID"]
        row["Called SNP genotypes (n)"] = str(calls[iid])
        row["QC SNP sites (n)"] = str(n_sites)
        row["Genotype call rate (%)"] = f"{100 * calls[iid] / n_sites:.4f}"
        writer.writerow(row)

print(f"Wrote {out_path}: 22 samples, {n_sites:,} pre-LD SNPs")
PY

cp "$INPUT_RUN/source_full_depth_joint_call_run.txt" \
  "$OUT_RUN/source_full_depth_joint_call_run.txt"
printf '%s\n' "$PREFIX" > "$OUT_RUN/plink_input_prefix.txt"
