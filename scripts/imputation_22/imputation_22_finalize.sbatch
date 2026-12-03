#!/usr/bin/env bash
#SBATCH --job-name=imp22_roh
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/finalize_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/imputation_22/finalize_%j.err
set -euo pipefail
ROOT="${IMP22_ROOT:-/N/scratch/xta1/ZambiaElephants}"
RUN="${IMP22_RUN:?IMP22_RUN not set}"
SCRIPT_DIR="$ROOT/slurm/scripts/imputation_22"
PLINK="/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink"
module purge
module load gnu/14.2.0
module load python/3.12.4
module load java/1.8.0_131
TMP="$RUN/work"
mkdir -p "$TMP" "$RUN/roh"

STRATA=(adapterremoval_paired adapterremoval_collapsed current_fastp_paired fastp_merge_merged fastp_merge_paired)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
for panel in "${STRATA[@]}"; do
  panel_tped="$TMP/${panel}.tped"
  : > "$panel_tped"
  for chr in $(seq 1 27); do
    prefix="$RUN/beagle/${panel}/chr${chr}/imputed"
    python3 "$SCRIPT_DIR/beagle_to_zambia_tped.py" \
      "${prefix}.calls.beagle.gz.gprobs.gz" "${prefix}.calls.beagle.gz.r2" "$RUN/lists/${panel}.bamlist" \
      "$TMP/${panel}.chr${chr}.tped"
    cat "$TMP/${panel}.chr${chr}.tped" >> "$panel_tped"
  done
  tfam="$TMP/${panel}.tfam"
  : > "$tfam"
  for s in "${ZAMBIA[@]}"; do printf '%s\t%s\t0\t0\t0\t-9\n' "$s" "$s" >> "$tfam"; done
  out="$RUN/roh/${panel}/roh"
  mkdir -p "$(dirname "$out")"
  "$PLINK" --memory 24000 --tfile "$TMP/${panel}" --chr-set 27 --allow-extra-chr --double-id \
    --homozyg --homozyg-kb 1000 --homozyg-snp 100 --homozyg-density 50 \
    --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-threshold 0.05 \
    --homozyg-window-het 3 --homozyg-window-missing 20 --out "$out"
done

python3 - "$RUN" <<'PY'
import csv, glob, os, sys
run=sys.argv[1]
out=os.path.join(run,"roh_by_sample.tsv")
with open(out,"w",newline="") as dst:
    w=csv.writer(dst,delimiter="\t")
    w.writerow(["panel","sample","ROH_segments","total_ROH_kb","FROH_pct"])
    for hom in sorted(glob.glob(os.path.join(run,"roh","*","roh.hom.indiv"))):
        panel=os.path.basename(os.path.dirname(hom))
        rows={}
        with open(hom) as fh:
            for line in fh:
                f=line.split()
                if not f or f[0]=="FID": continue
                try: rows[f[1]]=(int(f[3]),float(f[4]))
                except (ValueError,IndexError): continue
        for i in range(1,9):
            s=f"Zambia{i:02d}"
            n,kb=rows.get(s,(0,0.0))
            w.writerow([panel,s,n,f"{kb:.2f}",f"{100*kb/2663685.809:.6f}"])
print(out)
PY
echo "Completed imputation based Zambia ROH exploration: $RUN"
