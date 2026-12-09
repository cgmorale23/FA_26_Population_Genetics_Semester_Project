#!/usr/bin/env python3
"""Compute full-reference mean depth and >=1x breadth for unit BAMs.

Unit BAMs are combined by branch, cohort, sample, and read type through a
single samtools coverage invocation per group. This reads the complete BAMs;
it does not use the 64-window pilot regions.
"""

import argparse
import csv
import os
import re
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def load_groups(root, manifest):
    root = Path(root).resolve()
    manifest = Path(manifest)
    if not manifest.is_absolute():
        manifest = root / manifest
    if not manifest.is_file():
        raise ValueError("Missing BAM inventory: {}".format(manifest))

    groups = defaultdict(list)
    with manifest.open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            value = line.strip()
            if not value or value.startswith("#"):
                continue
            listed = Path(value)
            if listed.is_absolute():
                bam = listed.resolve()
                try:
                    relative = bam.relative_to((root / "mapping/sensitivity").resolve())
                except ValueError:
                    raise ValueError("Inventory line {} is outside mapping/sensitivity: {}".format(line_no, value))
            else:
                relative = listed
                if relative.parts[:2] == ("mapping", "sensitivity"):
                    relative = Path(*relative.parts[2:])
                bam = root / "mapping/sensitivity" / relative
            if not bam.is_file():
                raise ValueError("BAM on inventory line {} is missing: {}".format(line_no, bam))

            parts = relative.parts
            if len(parts) < 4 or parts[1] != "unit_bams":
                raise ValueError("Expected BRANCH/unit_bams/COHORT/file.bam, got: {}".format(value))
            match = re.match(r"^(.*)\.(paired|merged|collapsed)\.cleanup\.bam$", Path(parts[-1]).name)
            if not match:
                raise ValueError("Cannot infer sample/read type from: {}".format(value))
            unit, read_type = match.groups()
            sample = unit.split("__", 1)[0]
            key = (parts[0], parts[2], sample, read_type)
            groups[key].append((str(bam), value))

    if not groups:
        raise ValueError("No BAMs found in inventory: {}".format(manifest))
    return [(key, sorted(groups[key])) for key in sorted(groups)]


def reference_lengths(samtools, bam):
    proc = subprocess.run(
        [samtools, "view", "-H", bam],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    if proc.returncode:
        raise RuntimeError("Could not read BAM header {}: {}".format(bam, proc.stderr.strip()))
    result = {}
    for line in proc.stdout.splitlines():
        if line.startswith("@SQ\t"):
            tags = dict(part.split(":", 1) for part in line.split("\t")[1:] if ":" in part)
            if "SN" in tags and "LN" in tags:
                result[tags["SN"]] = int(tags["LN"])
    if not result:
        raise RuntimeError("No reference lengths found in BAM header: {}".format(bam))
    return result


def coverage_metrics(samtools, bam_paths, genome_length):
    # MAPQ >=20; retain primary mapped reads, including any reads already
    # carrying the duplicate flag, so this reports current pre-dedup depth.
    command = [
        samtools, "coverage", "-q", "20", "-d", "0",
        "--ff", "UNMAP,SECONDARY,QCFAIL,SUPPLEMENTARY",
    ] + bam_paths
    proc = subprocess.run(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    if proc.returncode:
        raise RuntimeError("samtools coverage failed: {}".format(proc.stderr.strip()))

    lines = [line for line in proc.stdout.splitlines() if line.strip()]
    if not lines:
        raise RuntimeError("samtools coverage returned no output")
    header = lines[0].lstrip("#").split("\t")
    needed = ("startpos", "endpos", "numreads", "covbases", "meandepth")
    if any(name not in header for name in needed):
        raise RuntimeError("Unexpected samtools coverage header: {}".format(lines[0]))
    index = {name: header.index(name) for name in needed}

    covered_bases = 0
    depth_sum = 0.0
    reads_counted = 0
    for line in lines[1:]:
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < len(header):
            raise RuntimeError("Malformed samtools coverage row: {}".format(line))
        length = int(fields[index["endpos"]]) - int(fields[index["startpos"]]) + 1
        covered_bases += int(fields[index["covbases"]])
        depth_sum += float(fields[index["meandepth"]]) * length
        reads_counted += int(fields[index["numreads"]])

    if covered_bases > genome_length:
        raise RuntimeError("Covered bases exceed total reference length")
    return {
        "reference_length_bp": genome_length,
        "covered_bases_1x": covered_bases,
        "breadth_1x_pct": 100.0 * covered_bases / genome_length,
        "mean_depth_x": depth_sum / genome_length,
        "reads_counted": reads_counted,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default="/N/scratch/xta1/ZambiaElephants")
    parser.add_argument("--manifest", default="qc/duplicate/all_unit_bams.txt")
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--samtools", default=os.environ.get("SAMTOOLS", "samtools"))
    parser.add_argument("--plan", action="store_true", help="Validate BAMs and list groups without scanning them")
    args = parser.parse_args()

    root = Path(args.root).resolve()
    groups = load_groups(root, args.manifest)
    if args.plan:
        print("Full-BAM groups: {}".format(len(groups)))
        print("Input BAM units: {}".format(sum(len(items) for _, items in groups)))
        for key, items in groups:
            print("{}\t{}\t{}\t{}\t{} BAM(s)".format(key[0], key[1], key[2], key[3], len(items)))
        return 0

    outdir = Path(args.outdir) if args.outdir else root / "qc/mapping/post_alignment/full_bam_depth_breadth"
    if not outdir.is_absolute():
        outdir = root / outdir
    outdir.mkdir(parents=True, exist_ok=True)
    by_sample_path = outdir / "full_bam_depth_breadth_by_sample.tsv"

    fields = [
        "branch", "analysis_group", "sample", "read_type", "bam_count", "bam_paths",
        "mapq_min", "duplicate_policy", "reference_length_bp", "covered_bases_1x",
        "breadth_1x_pct", "mean_depth_x", "reads_counted",
    ]
    results = []
    with by_sample_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for index, (key, entries) in enumerate(groups, 1):
            branch, cohort, sample, read_type = key
            bam_paths = [item[0] for item in entries]
            refs = reference_lengths(args.samtools, bam_paths[0])
            for bam in bam_paths[1:]:
                if reference_lengths(args.samtools, bam) != refs:
                    raise RuntimeError("Reference dictionaries differ within sample group {}".format(key))
            genome_length = sum(refs.values())
            metrics = coverage_metrics(args.samtools, bam_paths, genome_length)
            row = {
                "branch": branch,
                "analysis_group": cohort,
                "sample": sample,
                "read_type": read_type,
                "bam_count": len(bam_paths),
                "bam_paths": ";".join(item[1] for item in entries),
                "mapq_min": 20,
                "duplicate_policy": "include_DUP_flagged_reads",
            }
            row.update(metrics)
            row["breadth_1x_pct"] = "{:.6f}".format(metrics["breadth_1x_pct"])
            row["mean_depth_x"] = "{:.6f}".format(metrics["mean_depth_x"])
            writer.writerow(row)
            results.append(row)
            print(
                "[{}/{}] {} / {} / {} / {}: breadth={}%, mean_depth={}x".format(
                    index, len(groups), branch, cohort, sample, read_type,
                    row["breadth_1x_pct"], row["mean_depth_x"],
                ),
                flush=True,
            )

    summary_fields = [
        "branch", "analysis_group", "read_type", "n_samples",
        "median_breadth_1x_pct", "min_breadth_1x_pct", "max_breadth_1x_pct",
        "median_mean_depth_x", "min_mean_depth_x", "max_mean_depth_x",
    ]
    grouped = defaultdict(list)
    for row in results:
        grouped[(row["branch"], row["analysis_group"], row["read_type"])].append(row)
    summary_path = outdir / "full_bam_depth_breadth_by_cohort.tsv"
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for key in sorted(grouped):
            rows = grouped[key]
            breadth = [float(row["breadth_1x_pct"]) for row in rows]
            depth = [float(row["mean_depth_x"]) for row in rows]
            writer.writerow({
                "branch": key[0],
                "analysis_group": key[1],
                "read_type": key[2],
                "n_samples": len(rows),
                "median_breadth_1x_pct": "{:.6f}".format(statistics.median(breadth)),
                "min_breadth_1x_pct": "{:.6f}".format(min(breadth)),
                "max_breadth_1x_pct": "{:.6f}".format(max(breadth)),
                "median_mean_depth_x": "{:.6f}".format(statistics.median(depth)),
                "min_mean_depth_x": "{:.6f}".format(min(depth)),
                "max_mean_depth_x": "{:.6f}".format(max(depth)),
            })
    print("Wrote {}".format(by_sample_path))
    print("Wrote {}".format(summary_path))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:
        print("ERROR: {}".format(error), file=sys.stderr)
        sys.exit(1)
