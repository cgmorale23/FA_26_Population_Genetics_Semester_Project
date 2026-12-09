#!/usr/bin/env python3
"""Convert Beagle 3 gprobs to max-posterior PLINK TPED, with cohort QC.

Input rows are marker/alleleA/alleleB followed by three genotype probabilities
per sample (AA, AB, BB). No posterior-probability or R2 cutoff is imposed;
the most probable imputed genotype is used, then sites are filtered at MAF
0.05 and genotype missingness 0.05 across the supplied 22-sample cohort.
"""

import gzip
import math
import re
import sys


def die(message):
    raise SystemExit(message)


if len(sys.argv) != 4:
    die("Usage: beagle_gprobs_to_tped.py GPROBS.gz N_SAMPLES OUTPUT.tped")

path, n_arg, out_path = sys.argv[1:]
n_samples = int(n_arg)
expected = 3 + 3 * n_samples
written = 0
seen = 0
bad_marker = 0
bad_width = 0
filtered_maf = 0
filtered_missing = 0

with gzip.open(path, "rt") as src, open(out_path, "w") as dst:
    header = src.readline().split()
    if len(header) != expected:
        die(f"Unexpected gprobs header width {len(header)}; expected {expected}: {path}")

    for line in src:
        fields = line.split()
        if not fields:
            continue
        if len(fields) != expected:
            bad_width += 1
            continue
        seen += 1
        marker, allele_a, allele_b = fields[:3]
        match = re.fullmatch(r"(?:chr)?([0-9]+)[_:]([0-9]+)", marker)
        if not match:
            bad_marker += 1
            continue
        chrom, pos = int(match.group(1)), int(match.group(2))
        if not 1 <= chrom <= 27:
            bad_marker += 1
            continue
        if allele_a == allele_b:
            continue

        calls = []
        alt_dosage = 0
        missing = 0
        for i in range(n_samples):
            raw = fields[3 + 3 * i: 6 + 3 * i]
            try:
                probs = [float(x) for x in raw]
            except ValueError:
                calls.append(("0", "0"))
                missing += 1
                continue
            if not all(math.isfinite(x) for x in probs):
                calls.append(("0", "0"))
                missing += 1
                continue
            gt = max(range(3), key=probs.__getitem__)
            alt_dosage += gt
            # Recode alleles to PLINK-safe letters; original Beagle allele
            # labels can be numeric (including 0), which PLINK treats as missing.
            calls.append(("A", "A") if gt == 0 else
                         ("A", "C") if gt == 1 else ("C", "C"))

        if missing / n_samples > 0.05:
            filtered_missing += 1
            continue
        maf = min(alt_dosage, 2 * (n_samples - missing) - alt_dosage) / (2 * (n_samples - missing))
        if maf < 0.05:
            filtered_maf += 1
            continue

        flat = "\t".join(allele for pair in calls for allele in pair)
        dst.write(f"{chrom}\t{marker}\t0\t{pos}\t{flat}\n")
        written += 1

if written == 0:
    die(f"No variants passed filters in {path}; inspect allele/probability format.")
print(f"{path}\tseen={seen}\twritten={written}\tfiltered_maf={filtered_maf}"
      f"\tfiltered_missing={filtered_missing}\tbad_width={bad_width}"
      f"\tbad_marker={bad_marker}")
