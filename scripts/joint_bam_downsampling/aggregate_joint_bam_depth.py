#!/usr/bin/env python3
"""Aggregate joint-BAM depth task rows into per-sample and branch summaries."""
import csv, glob, os, statistics, sys

if len(sys.argv) != 2:
    raise SystemExit("Usage: aggregate_joint_bam_depth.py RUN_DIRECTORY")
run=sys.argv[1]
rows=[]
for path in sorted(glob.glob(os.path.join(run,"tasks","task_*.tsv"))):
    with open(path) as fh:
        for line in fh:
            f=line.rstrip("\n").split("\t")
            if len(f)!=8: continue
            branch,sample,cohort,bam,bases,covered,breadth,depth=f
            rows.append([branch,sample,cohort,bam,int(bases),int(covered),float(breadth),float(depth)])
if len(rows)!=44:
    raise SystemExit(f"Expected 44 completed per-BAM rows; found {len(rows)}")

sample_out=os.path.join(run,"joint_bam_depth_by_sample.tsv")
with open(sample_out,"w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t",lineterminator="\n")
    w.writerow(["branch","sample","cohort","bam","autosome_bases","covered_bases_1x","breadth_1x_pct","mean_depth_x"])
    w.writerows(sorted(rows,key=lambda r:(r[0],r[2],r[1])))

def quantile(xs,q):
    xs=sorted(xs)
    p=(len(xs)-1)*q
    lo=int(p); hi=min(lo+1,len(xs)-1)
    return xs[lo]+(xs[hi]-xs[lo])*(p-lo)

summary_out=os.path.join(run,"joint_bam_depth_distribution.tsv")
with open(summary_out,"w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t",lineterminator="\n")
    w.writerow(["branch","cohort","n_samples","min_depth_x","p10_depth_x","p25_depth_x","median_depth_x","p75_depth_x","p90_depth_x","max_depth_x"])
    for branch in ("adapterremoval","fastp_merge"):
        for cohort in ("zambia","public"):
            xs=[r[7] for r in rows if r[0]==branch and r[2]==cohort]
            w.writerow([branch,cohort,len(xs),f"{min(xs):.4f}",f"{quantile(xs,.10):.4f}",
                        f"{quantile(xs,.25):.4f}",f"{statistics.median(xs):.4f}",
                        f"{quantile(xs,.75):.4f}",f"{quantile(xs,.90):.4f}",f"{max(xs):.4f}"])
print(sample_out)
print(summary_out)
