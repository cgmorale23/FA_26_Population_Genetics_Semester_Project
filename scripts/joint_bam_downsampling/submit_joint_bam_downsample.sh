#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 DEPTH_RUN TARGETS_TSV" >&2
  echo "TARGETS_TSV: two tab-separated columns: branch and target mean depth (x)." >&2
  exit 2
fi
ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
DEPTH_RUN=$1
TARGETS_TSV=$2
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_downsampling}"
DS_RUN="${DS_RUN:-$ROOT/qc/roh/joint_bam_downsample/$(date +%Y%m%d_%H%M%S)}"
DEPTH_TSV="$DEPTH_RUN/joint_bam_depth_by_sample.tsv"
[[ -s "$DEPTH_TSV" ]] || { echo "Missing aggregated depth table: $DEPTH_TSV" >&2; exit 2; }
[[ -s "$TARGETS_TSV" ]] || { echo "Missing targets table: $TARGETS_TSV" >&2; exit 2; }
[[ -r "$SCRIPT_DIR/joint_bam_downsample_array.sbatch" ]] || { echo "Missing array script" >&2; exit 2; }

mkdir -p "$DS_RUN/actual_depth" "$ROOT/slurm/logs/joint_bam_downsampling"
export DEPTH_TSV TARGETS_TSV OUT_MANIFEST="$DS_RUN/downsample_manifest.tsv"
python3 - <<'PY'
import csv, os
depth={}
with open(os.environ["DEPTH_TSV"]) as f:
    for r in csv.DictReader(f,delimiter="\t"):
        depth[(r["branch"],r["sample"])]=r
targets={}
with open(os.environ["TARGETS_TSV"]) as f:
    for line in f:
        if not line.strip() or line.lstrip().startswith("#"): continue
        branch,target=line.rstrip("\n").split("\t")[:2]
        targets[branch]=float(target)
branches=("adapterremoval","fastp_merge")
if set(targets)!=set(branches):
    raise SystemExit("Targets file must provide exactly adapterremoval and fastp_merge targets")
if any(v <= 0 for v in targets.values()):
    raise SystemExit("Target depths must be positive")
public=sorted({s for (b,s),r in depth.items() if r["cohort"]=="public"})
eligible=[]
for sample in public:
    pair=[]
    for branch in branches:
        r=depth.get((branch,sample))
        if r is None or float(r["mean_depth_x"])<=targets[branch]:
            pair=[]; break
        pair.append((branch,r,targets[branch]))
    if pair: eligible.append((sample,pair))
if not eligible:
    raise SystemExit("No public samples are above both branch targets; lower targets or inspect distributions")
with open(os.environ["OUT_MANIFEST"],"w") as out:
    for sample,pair in eligible:
        for branch,r,target in pair:
            observed=float(r["mean_depth_x"])
            fraction=target/observed
            out.write(f"{branch}\t{sample}\t{r['bam']}\t{observed:.8f}\t{target:.8f}\t{fraction:.10f}\n")
print(f"Eligible common public samples: {len(eligible)}")
print("Samples:",", ".join(s for s,_ in eligible))
print("Downsample jobs:",2*len(eligible))
PY

n=$(wc -l < "$DS_RUN/downsample_manifest.tsv")
printf '%s\n' "$DS_RUN" > "$ROOT/qc/roh/joint_bam_downsample/LATEST_RUN"
job=$(sbatch --parsable --array="1-${n}%8" --export=ALL,JOINT_DS_RUN="$DS_RUN" \
  "$SCRIPT_DIR/joint_bam_downsample_array.sbatch")
job=${job%%;*}
echo "Downsample run: $DS_RUN"
echo "Array job: $job"
echo "Targets: $TARGETS_TSV"
