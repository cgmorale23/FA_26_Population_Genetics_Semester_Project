#!/usr/bin/env python3
"""Audit per-sample maximum genotype-probability confidence in Beagle 3 gprobs."""
import gzip
import math
import sys

if len(sys.argv) != 2:
    raise SystemExit("Usage: audit_beagle_gprobs_confidence.py FILE.gprobs.gz")

path = sys.argv[1]
samples = ["DS1506", "DS1507", "KR0027", "KR0068", "KR0116", "KR0138",
           "LO3503", "LO3505", "NA5205", "NA5206", "NA5207", "NA5208",
           "QE0870", "QE2798", "Zambia01", "Zambia02", "Zambia03",
           "Zambia04", "Zambia05", "Zambia06", "Zambia07", "Zambia08"]
n = len(samples)
expected = 3 + 3 * n
count = [0] * n
sum_max = [0.0] * n
below90 = [0] * n
below95 = [0] * n
hets = [0] * n
bad = [0] * n
sites = 0

with gzip.open(path, "rt") as src:
    header = src.readline().split()
    if len(header) != expected:
        raise SystemExit(f"Header has {len(header)} columns; expected {expected}")
    for line in src:
        f = line.split()
        if not f:
            continue
        if len(f) != expected:
            continue
        sites += 1
        for i in range(n):
            try:
                gp = [float(x) for x in f[3 + 3*i:6 + 3*i]]
            except ValueError:
                bad[i] += 1
                continue
            if not all(math.isfinite(x) for x in gp):
                bad[i] += 1
                continue
            m = max(gp)
            count[i] += 1
            sum_max[i] += m
            below90[i] += m < .90
            below95[i] += m < .95
            hets[i] += gp.index(m) == 1

print(f"file={path}\tsites={sites}")
print("sample\tcalled_sites\tmean_max_GP\tfrac_maxGP_lt_0.90\tfrac_maxGP_lt_0.95\tmax_call_het_fraction\tinvalid_GP_rows")
for i, sample in enumerate(samples):
    d = count[i] or 1
    print(f"{sample}\t{count[i]}\t{sum_max[i]/d:.6f}\t{below90[i]/d:.6f}\t{below95[i]/d:.6f}\t{hets[i]/d:.6f}\t{bad[i]}")

