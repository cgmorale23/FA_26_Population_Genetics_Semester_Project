#!/usr/bin/env python3
"""Filter Beagle 3.3 probabilities and write public-sample-only PLINK TPED."""

import gzip
import math
import os
import sys

if len(sys.argv) != 5:
    raise SystemExit(
        "Usage: beagle_to_public_tped.py GPROBS.gz R2_FILE PANEL_BAMLIST OUTPUT_TPED"
    )

gprobs_path, r2_path, bamlist_path, out_path = sys.argv[1:]

samples = [
    os.path.basename(line.strip()).split(".", 1)[0]
    for line in open(bamlist_path, encoding="utf-8")
    if line.strip()
]
public_indices = [i for i, sample in enumerate(samples) if not sample.startswith("Zambia")]
public_samples = [samples[i] for i in public_indices]

expected_public = {
    "DS1506", "DS1507", "KR0027", "KR0068", "KR0116", "KR0138",
    "LO3503", "LO3505", "NA5205", "NA5206", "NA5207", "NA5208",
    "QE0870", "QE2798",
}
if len(samples) != 22 or len(public_indices) != 14 or set(public_samples) != expected_public:
    raise SystemExit(
        f"Unexpected panel samples: total={len(samples)}, "
        f"public={len(public_indices)}, IDs={public_samples}"
    )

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

# ANGSD/Beagle uses numeric allele labels in this dataset.
# Map labels consistently to valid PLINK alleles while preserving genotype state.
plink_alleles = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "0": "A", "1": "C", "2": "G", "3": "T",
}

counts = {"rows": 0, "r2_pass": 0, "posterior_pass": 0, "maf_pass": 0, "written": 0}

with open_text(gprobs_path) as source, open(out_path, "w", encoding="utf-8") as dest:
    header = source.readline().split()
    expected_width = 3 + 3 * len(samples)
    if len(header) != expected_width:
        raise SystemExit(
            f"Unexpected gprobs header width {len(header)}; expected {expected_width}"
        )

    for line in source:
        fields = line.split()
        if len(fields) != expected_width:
            continue

        counts["rows"] += 1
        marker, allele_a, allele_b = fields[:3]

        if allele_a not in plink_alleles or allele_b not in plink_alleles:
            continue
        if r2.get(marker, 0.0) <= 0.95:
            continue
        counts["r2_pass"] += 1

        try:
            gps = [
                [float(x) for x in fields[3 + 3*i : 6 + 3*i]]
                for i in range(len(samples))
            ]
        except ValueError:
            continue

        if any(
            len(g) != 3 or not all(math.isfinite(x) for x in g)
            for g in gps
        ):
            continue

        # Keep the same all-22 posterior threshold as the Zambia finalizer.
        if any(max(g) <= 0.95 for g in gps):
            continue
        counts["posterior_pass"] += 1

        alt_dosage = sum(g[1] + 2*g[2] for g in gps)
        maf = min(alt_dosage, 2*len(samples) - alt_dosage) / (2*len(samples))
        if maf < 0.05:
            continue
        counts["maf_pass"] += 1

        normalized = marker.replace(":", "_")
        try:
            chrom, position = normalized.rsplit("_", 1)
            chrom = chrom.removeprefix("chr")
            chrom_num, position_num = int(chrom), int(position)
        except ValueError:
            continue

        a1, a2 = plink_alleles[allele_a], plink_alleles[allele_b]
        genotypes = []
        for i in public_indices:
            g = gps[i]
            gt = max(range(3), key=g.__getitem__)
            if gt == 0:
                genotypes.extend((a1, a1))
            elif gt == 1:
                genotypes.extend((a1, a2))
            else:
                genotypes.extend((a2, a2))

        dest.write(
            f"{chrom_num}\t{marker}\t0\t{position_num}\t"
            + "\t".join(genotypes)
            + "\n"
        )
        counts["written"] += 1

print("Samples:", ",".join(public_samples))
print("Filter counts:", " ".join(f"{k}={v}" for k, v in counts.items()))
print(f"Wrote {counts['written']} markers to {out_path}")
