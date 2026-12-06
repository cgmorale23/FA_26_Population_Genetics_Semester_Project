#!/usr/bin/env python3
import csv
import glob
import os
import statistics
import sys

base, sens = sys.argv[1:3]
autosome_kb = 2663685.809

def read_indiv(path):
    rows = {}
    with open(path) as handle:
        for line in handle:
            f = line.split()
            if not f or f[0] == "FID":
                continue
            try:
                rows[f[1]] = (int(f[3]), float(f[4]))
            except (ValueError, IndexError):
                continue
    if len(rows) != 22:
        raise SystemExit(f"{path}: expected 22 samples, found {len(rows)}")
    return rows

def cohort(sample):
    return "zambia" if sample.startswith("Zambia") else "public"

def write_tsv(path, header, rows):
    with open(path, "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

baseline_rows = []
for branch in ("adapterremoval", "fastp_merge"):
    path = os.path.join(base, branch, "roh.hom.indiv")
    for sample, (segments, kb) in sorted(read_indiv(path).items()):
        baseline_rows.append([
            branch, sample, cohort(sample), segments, f"{kb:.2f}",
            f"{100*kb/autosome_kb:.6f}"
        ])

write_tsv(
    os.path.join(base, "roh_by_sample.tsv"),
    ["branch", "sample", "cohort", "ROH_segments", "total_ROH_kb", "FROH_pct"],
    baseline_rows
)

reports = sorted(glob.glob(os.path.join(sens, "*", "L*", "roh.hom.indiv")))
if len(reports) != 20:
    raise SystemExit(f"Expected 20 sensitivity reports, found {len(reports)}")

sample_rows = []
groups = {}
for path in reports:
    setting = os.path.basename(os.path.dirname(path))
    branch = os.path.basename(os.path.dirname(os.path.dirname(path)))
    for sample, (segments, kb) in sorted(read_indiv(path).items()):
        grp = cohort(sample)
        froh = 100 * kb / autosome_kb
        sample_rows.append([
            branch, setting, grp, sample, segments, f"{kb:.2f}", f"{froh:.6f}"
        ])
        for group in (grp, "all22"):
            groups.setdefault((branch, setting, group), []).append(
                (segments, kb, froh)
            )

write_tsv(
    os.path.join(sens, "likelihood_sensitivity_by_sample.tsv"),
    ["branch", "setting", "cohort", "sample", "ROH_segments",
     "total_ROH_kb", "FROH_pct"],
    sample_rows
)

cohort_rows = []
for (branch, setting, group), vals in sorted(groups.items()):
    frohs = [x[2] for x in vals]
    cohort_rows.append([
        branch, setting, group, len(vals),
        f"{statistics.mean(x[0] for x in vals):.2f}",
        f"{statistics.mean(x[1] for x in vals):.2f}",
        f"{statistics.mean(frohs):.6f}",
        f"{statistics.median(frohs):.6f}",
        sum(x[0] > 0 for x in vals)
    ])

write_tsv(
    os.path.join(sens, "likelihood_sensitivity_by_cohort.tsv"),
    ["branch", "setting", "cohort", "n_samples", "mean_segments",
     "mean_total_ROH_kb", "mean_FROH_pct", "median_FROH_pct",
     "individuals_with_ROH"],
    cohort_rows
)

print(os.path.join(base, "roh_by_sample.tsv"))
print(os.path.join(sens, "likelihood_sensitivity_by_sample.tsv"))
print(os.path.join(sens, "likelihood_sensitivity_by_cohort.tsv"))
