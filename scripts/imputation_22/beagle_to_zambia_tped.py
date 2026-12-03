#!/usr/bin/env python3
"""Filter Beagle 3.3 gprobs by posterior and R2; emit Zambia-only PLINK TPED."""
import gzip
import math
import sys

if len(sys.argv) != 5:
    raise SystemExit("Usage: beagle_to_zambia_tped.py GPROBS.gz R2_FILE PANEL_BAMLIST OUTPUT_TPED")
gprobs_path, r2_path, bamlist_path, out_path = sys.argv[1:]

samples = [line.rstrip("\n").split("/")[-1].split(".", 1)[0]
           for line in open(bamlist_path) if line.strip()]
zambia = [i for i, s in enumerate(samples) if s.startswith("Zambia")]
if len(samples) != 22 or len(zambia) != 8:
    raise SystemExit(f"Expected 22 panel samples and 8 Zambia; got {len(samples)} and {len(zambia)}")

def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

# Beagle 3.3 R2 report columns: marker, allele1, allele2, frequency, R2.
r2 = {}
with open(r2_path) as fh:
    for line in fh:
        f = line.split()
        if not f or f[0].lower() in {"marker", "id"}:
            continue
        try:
            r2[f[0]] = float(f[-1])
        except (ValueError, IndexError):
            continue

alleles = {"A": "A", "C": "C", "G": "G", "T": "T", "0": "A", "1": "C", "2": "G", "3": "T"}
kept = 0
with opener(gprobs_path) as src, open(out_path, "w") as dst:
    header = src.readline().split()
    # Gprobs rows have marker/allele1/allele2 then 3 probabilities per sample.
    if len(header) != 3 + 3 * len(samples):
        raise SystemExit(f"Unexpected Beagle gprobs header width {len(header)}; expected {3+3*len(samples)}")
    for line in src:
        f = line.split()
        if len(f) != 3 + 3 * len(samples):
            continue
        marker, a1, a2 = f[:3]
        if a1 not in alleles or a2 not in alleles or r2.get(marker, 0.0) <= 0.95:
            continue
        try:
            gps = [[float(x) for x in f[3+3*i:6+3*i]] for i in range(len(samples))]
        except ValueError:
            continue
        if any(len(g) != 3 or not all(math.isfinite(x) for x in g) for g in gps):
            continue
        # Require a confident posterior call for all 22 individuals before using the site.
        if any(max(g) <= 0.95 for g in gps):
            continue
        # Estimate MAF across all 22 using posterior expected ALT dosage.
        alt_dosage = sum(g[1] + 2*g[2] for g in gps)
        maf = min(alt_dosage, 2*len(samples)-alt_dosage) / (2*len(samples))
        if maf < 0.05:
            continue
        normalized = marker.replace(":", "_")
        chrom, pos = normalized.rsplit("_", 1)
        chrom = chrom.removeprefix("chr")
        try:
            chrom_num, pos_num = int(chrom), int(pos)
        except ValueError:
            continue
        plink_a1, plink_a2 = alleles[a1], alleles[a2]
        genotypes = []
        for i in zambia:
            g = gps[i]
            gt = max(range(3), key=g.__getitem__)
            genotypes.extend((plink_a1, plink_a1) if gt == 0 else (plink_a1, plink_a2) if gt == 1 else (plink_a2, plink_a2))
        dst.write(f"{chrom_num}\t{marker}\t0\t{pos_num}\t" + "\t".join(genotypes) + "\n")
        kept += 1
print(f"Wrote {kept} high-confidence markers to {out_path}")
