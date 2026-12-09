#!/usr/bin/env bash
#SBATCH --job-name=joint_beagle_roh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_angsd_beagle_plink/finalize_previous_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_angsd_beagle_plink/finalize_previous_%j.err

set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${RUN:?Set RUN to the completed joint ANGSD/Beagle run directory}"
PLINK="${PLINK:-/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink}"
LIST_DIR="${LIST_DIR:-$RUN/lists}"
OUT="$RUN/roh_previous_readtype_method"
AUTOSOME_KB="2663685.809"

module purge
module load gnu/14.2.0
module load python/3.12.4

[[ -x "$PLINK" ]] || { echo "Missing PLINK executable: $PLINK" >&2; exit 2; }
[[ -d "$RUN/beagle" ]] || { echo "Missing Beagle directory: $RUN/beagle" >&2; exit 2; }

mkdir -p "$OUT" "$ROOT/slurm/logs/joint_bam_angsd_beagle_plink"

for branch in adapterremoval fastp_merge; do
    list="$LIST_DIR/${branch}.bamlist"
    branch_out="$OUT/$branch"
    work="$branch_out/work"
    mkdir -p "$work"

    [[ -s "$list" ]] || { echo "Missing sample BAM list: $list" >&2; exit 2; }

    mapfile -t samples < <(python3 - "$list" <<'PY'
import os, sys
for line in open(sys.argv[1]):
    path = line.strip()
    if path:
        name = os.path.basename(path)
        if name.endswith('.bam'):
            name = name[:-4]
        name = name.split('.', 1)[0]
        print(name)
PY
)
    [[ "${#samples[@]}" -eq 22 ]] || {
        echo "Expected 22 samples in $list; found ${#samples[@]}" >&2
        exit 2
    }

    tfam="$work/${branch}.tfam"
    : > "$tfam"
    for sample in "${samples[@]}"; do
        printf '%s\t%s\t0\t0\t0\t-9\n' "$sample" "$sample" >> "$tfam"
    done

    panel_tped="$work/${branch}.tped"
    : > "$panel_tped"

    for chr in $(seq 1 27); do
        prefix="$RUN/beagle/$branch/chr${chr}/imputed"
        gprobs="${prefix}.calls.beagle.gz.gprobs.gz"
        r2file="${prefix}.calls.beagle.gz.r2"
        chr_tped="$work/${branch}.chr${chr}.tped"

        [[ -s "$gprobs" && -s "$r2file" ]] || {
            echo "Missing Beagle gprobs/R2 for $branch chr${chr}: $gprobs / $r2file" >&2
            exit 2
        }

        python3 - "$gprobs" "$r2file" "$chr" "$chr_tped" "${#samples[@]}" <<'PY'
import gzip, math, sys

gprobs_path, r2_path, expected_chr, out_path, n_text = sys.argv[1:]
n = int(n_text)

r2 = {}
with open(r2_path) as fh:
    for line in fh:
        f = line.split()
        if len(f) < 2:
            continue
        try:
            r2[f[0]] = float(f[-1])
        except ValueError:
            continue

kept = 0
seen = 0
with gzip.open(gprobs_path, 'rt') as src, open(out_path, 'w') as dst:
    header = src.readline().split()
    if len(header) != 3 + 3*n:
        raise SystemExit(
            f'Unexpected gprobs header width {len(header)}; expected {3 + 3*n}: {gprobs_path}'
        )

    for line in src:
        f = line.split()
        if len(f) != 3 + 3*n:
            continue
        seen += 1
        marker, allele1, allele2 = f[:3]
        marker_r2 = r2.get(marker, float('-inf'))
        if not math.isfinite(marker_r2) or marker_r2 <= 0.95:
            continue

        try:
            chrom, pos = marker.rsplit('_', 1)
            chrom = chrom.removeprefix('chr')
            if int(chrom) != int(expected_chr):
                continue
            pos = int(pos)
            gps = [[float(x) for x in f[3+3*i:6+3*i]] for i in range(n)]
        except (ValueError, IndexError):
            continue

        if any(len(g) != 3 or not all(math.isfinite(x) for x in g) for g in gps):
            continue
        if any(max(g) <= 0.95 for g in gps):
            continue

        # Estimate MAF from posterior expected alternate-allele dosage,
        # matching the previous read-type converter.
        alt_dosage = sum(g[1] + 2*g[2] for g in gps)
        maf = min(alt_dosage, 2*n-alt_dosage) / (2*n)
        if maf < 0.05:
            continue

        # Beagle may encode alleles as 0/1/2 rather than nucleotide letters.
        # PLINK accepts arbitrary non-missing allele labels; use A/C labels
        # for numeric/symbolic allele codes while preserving A/C/G/T alleles.
        if allele1 in {'A','C','G','T'} and allele2 in {'A','C','G','T'}:
            a1, a2 = allele1, allele2
        else:
            a1, a2 = 'A', 'C'

        genotypes = []
        for g in gps:
            call = max(range(3), key=g.__getitem__)
            if call == 0:
                genotypes.extend((a1, a1))
            elif call == 1:
                genotypes.extend((a1, a2))
            else:
                genotypes.extend((a2, a2))

        dst.write(f'{expected_chr}\t{marker}\t0\t{pos}\t' + '\t'.join(genotypes) + '\n')
        kept += 1

print(f'{expected_chr}\tinput={seen}\tretained={kept}')
PY
        cat "$chr_tped" >> "$panel_tped"
    done

    [[ -s "$panel_tped" ]] || { echo "No retained TPED sites for $branch" >&2; exit 2; }

    prefix="$branch_out/roh"
    "$PLINK" --tfile "$work/${branch}" --chr-set 27 --allow-extra-chr \
        --homozyg --homozyg-kb 1000 --homozyg-snp 100 --homozyg-density 50 \
        --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-threshold 0.05 \
        --homozyg-window-het 3 --homozyg-window-missing 20 --out "$prefix"

    [[ -s "$prefix.hom.indiv" ]] || { echo "Missing PLINK individual ROH report: $prefix.hom.indiv" >&2; exit 2; }
done

python3 - "$OUT" "$AUTOSOME_KB" <<'PY'
import csv, glob, os, sys

out, autosome_kb = sys.argv[1], float(sys.argv[2])
summary = os.path.join(out, 'roh_by_sample.tsv')
with open(summary, 'w', newline='') as dst:
    w = csv.writer(dst, delimiter='\t')
    w.writerow(['branch','sample','ROH_segments','total_ROH_kb','FROH_pct'])
    for path in sorted(glob.glob(os.path.join(out, '*', 'roh.hom.indiv'))):
        branch = os.path.basename(os.path.dirname(os.path.dirname(path)))
        with open(path) as fh:
            for line in fh:
                f = line.split()
                if len(f) < 5 or f[0] == 'FID':
                    continue
                try:
                    sample, nseg, kb = f[1], int(f[3]), float(f[4])
                except (ValueError, IndexError):
                    continue
                w.writerow([branch, sample, nseg, f'{kb:.2f}', f'{100*kb/autosome_kb:.6f}'])
print(summary)
PY

echo "Completed previous read-type-style joint Beagle ROH workflow: $OUT"
