#!/usr/bin/env bash
#SBATCH --job-name=joint_roh_sum
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/aggregate_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/joint_bam_roh/aggregate_%j.err
set -euo pipefail
RUN="${JOINT_ROH_RUN:?Set JOINT_ROH_RUN}"
python3 - "$RUN" <<'PY'
import csv, glob, os, sys

run=sys.argv[1]
denominator_kb=2663685.809
samples=["DS1506","DS1507","KR0027","KR0068","KR0116","KR0138","LO3503","LO3505",
         "NA5205","NA5206","NA5207","NA5208","QE0870","QE2798",
         "Zambia01","Zambia02","Zambia03","Zambia04","Zambia05","Zambia06","Zambia07","Zambia08"]
settings=[]
for name, vals in [
    ("baseline", (1000,100,3,20)),
    ("min_ROH_500kb", (500,100,3,20)), ("min_ROH_1500kb", (1500,100,3,20)),
    ("min_SNPs_50", (1000,50,3,20)), ("min_SNPs_150", (1000,150,3,20)),
    ("window_het_1", (1000,100,1,20)), ("window_het_5", (1000,100,5,20)),
    ("window_missing_5", (1000,100,3,5)), ("window_missing_10", (1000,100,3,10)),
    ("window_missing_40", (1000,100,3,40))]:
    settings.append((name, *vals))

sample_rows=[]
summary_rows=[]
for branch in ("adapterremoval", "fastp_merge"):
    for name, length, min_snps, het, missing in settings:
        hom=f"{run}/roh/{branch}/L{length}_S{min_snps}_H{het}_M{missing}/roh.hom.indiv"
        if not os.path.isfile(hom):
            raise SystemExit(f"Missing PLINK individual report: {hom}")
        vals={}
        with open(hom) as fh:
            for line in fh:
                f=line.split()
                if not f or f[0].upper()=="FID":
                    continue
                try: vals[f[1]]=(int(float(f[3])), float(f[4]))
                except (ValueError,IndexError): continue
        for cohort, members in (("public", samples[:14]), ("zambia", samples[14:])):
            per=[]
            for sample in members:
                n,kb=vals.get(sample,(0,0.0))
                froh=100*kb/denominator_kb
                sample_rows.append([branch,cohort,name,length,min_snps,het,missing,sample,n,f"{kb:.3f}",f"{froh:.6f}"])
                per.append((n,kb,froh))
            n_ind=len(per)
            summary_rows.append([branch,cohort,name,length,min_snps,het,missing,n_ind,
                sum(x[0]>0 for x in per),f"{sum(x[0] for x in per)/n_ind:.4f}",
                f"{sum(x[1] for x in per)/n_ind:.3f}",f"{sum(x[2] for x in per)/n_ind:.6f}"])

with open(os.path.join(run,"joint_roh_by_sample.tsv"),"w",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["branch","cohort","scenario","min_ROH_kb","min_SNPs","window_het","window_missing","sample","ROH_segments","total_ROH_kb","FROH_pct"])
    w.writerows(sample_rows)
with open(os.path.join(run,"joint_roh_group_summary.tsv"),"w",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["branch","cohort","scenario","min_ROH_kb","min_SNPs","window_het","window_missing","n_samples","individuals_with_ROH","mean_ROH_segments","mean_total_ROH_kb","mean_FROH_pct"])
    w.writerows(summary_rows)
print(os.path.join(run,"joint_roh_by_sample.tsv"))
print(os.path.join(run,"joint_roh_group_summary.tsv"))
PY
echo "Completed joint-BAM hard-call ROH baseline and one-factor sensitivity summaries: $RUN"
