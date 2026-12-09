#!/usr/bin/env python3
"""Apply read-type Beagle filters and emit all 22 samples as PLINK TPED."""
import gzip
import math
import os
import sys

if len(sys.argv) != 5:
    raise SystemExit("Usage: beagle22_to_tped.py GPROBS.gz R2_FILE BAMLIST OUTPUT_TPED")

gprobs_path, r2_path, bamlist_path, out_path = sys.argv[1:]
samples = [
    os.path.basename(line.strip()).split(".", 1)[0]
    for line in open(bamlist_path, encoding="utf-8")
    if line.strip()
]
expected_public = {
    "DS1506", "DS1507", "KR0027", "KR0068", "KR0116", "KR0138",
    "LO3503", "LO3505", "NA5205", "NA5206", "NA5207", "NA5208",
    "QE0870", "QE2798",
}
expected_zambia = {f"Zambia{i:02d}" for i in range(1, 9)}
if len(samples) != 22 or len(set(samples)) != 22:
    raise SystemExit(f"Expected 22 unique BAM-list samples; got {len(samples)}")
if set(samples) != expected_public | expected_zambia:
    raise SystemExit(f"Unexpected sample IDs in BAM list: {samples}")


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


r2 = {}
with open(r2_path, encoding="utf-8") as handle:
    for line in handle:
        fields = line.split()
        if not fields or fields[0].lower() in {"marker", "id"}:
            continue
        try:
            r2[fields[0]] = float(fields[-1])
        except (ValueError, IndexError):
            continue

allele_map = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "0": "A", "1": "C", "2": "G", "3": "T",
}
counts = {"rows": 0, "r2_pass": 0, "gp_pass": 0, "maf_pass": 0, "written": 0}
with open_text(gprobs_path) as source, open(out_path, "w", encoding="utf-8") as dest:
    header = source.readline().split()
    width = 3 + 3 * len(samples)
    if len(header) != width:
        raise SystemExit(f"Unexpected gprobs header width {len(header)}; expected {width}")

    for line in source:
        fields = line.split()
        if len(fields) != width:
            continue
        counts["rows"] += 1
        marker, allele_a, allele_b = fields[:3]
        if allele_a not in allele_map or allele_b not in allele_map:
            continue
        if r2.get(marker, 0.0) <= 0.95:
            continue
        counts["r2_pass"] += 1
        try:
            gps = [
                [float(x) for x in fields[3 + 3*i:6 + 3*i]]
                for i in range(len(samples))
            ]
        except ValueError:
            continue
        if any(not all(math.isfinite(x) for x in g) for g in gps):
            continue
        # Match the earlier read-type workflow: each site must pass in all 22 samples.
        if any(max(g) <= 0.95 for g in gps):
            continue
        counts["gp_pass"] += 1

        # MAF uses posterior expected dosage across all 22 samples.
        alt_dosage = sum(g[1] + 2*g[2] for g in gps)
        maf = min(alt_dosage, 2*len(samples) - alt_dosage) / (2*len(samples))
        if maf < 0.05:
            continue
        counts["maf_pass"] += 1

        normalized = marker.replace(":", "_")
        try:
            chrom, position = normalized.rsplit("_", 1)
            chrom_num = int(chrom.removeprefix("chr"))
            position_num = int(position)
        except ValueError:
            continue

        a1, a2 = allele_map[allele_a], allele_map[allele_b]
        genotypes = []
        for g in gps:
            gt = max(range(3), key=g.__getitem__)
            genotypes.extend((a1, a1) if gt == 0 else (a1, a2) if gt == 1 else (a2, a2))
        dest.write(
            f"{chrom_num}\t{marker}\t0\t{position_num}\t"
            + "\t".join(genotypes) + "\n"
        )
        counts["written"] += 1

print("Samples in BAM-list order:", ",".join(samples))
print("Filter counts:", " ".join(f"{k}={v}" for k, v in counts.items()))
print(f"Wrote {counts['written']} TPED markers to {out_path}")
