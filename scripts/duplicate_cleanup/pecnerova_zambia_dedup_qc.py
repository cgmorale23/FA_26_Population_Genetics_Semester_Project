#!/usr/bin/env python3
"""Validate and summarize physically deduplicated Zambia BAMs."""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path


FIELDS = [
    "task_id",
    "sample",
    "branch",
    "read_type",
    "bam_path",
    "size_gib",
    "qc_status",
    "qc_message",
    "records_before",
    "duplicate_records_removed_in_filter",
    "records_after_summary",
    "records_after_flagstat",
    "records_after_idxstats",
    "primary_records",
    "primary_mapped",
    "primary_mapping_rate_pct",
    "properly_paired",
    "duplicate_flagged_records_remaining",
    "cleanup_method",
]


def run(command: list[str], capture: bool = True) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(
            command,
            check=True,
            text=True,
            stdout=subprocess.PIPE if capture else None,
            stderr=subprocess.PIPE if capture else None,
        )
    except subprocess.CalledProcessError as error:
        detail = error.stderr.strip() if error.stderr else ""
        raise RuntimeError(f"Command failed ({error.returncode}): {command!r}; {detail}") from error


def parse_key_value(path: Path) -> dict[str, str]:
    values = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 1)
            if len(fields) == 2:
                values[fields[0]] = fields[1]
    return values


def parse_flagstat(text: str) -> dict[str, int | float]:
    counts: dict[str, int | float] = {}
    for line in text.splitlines():
        match = re.match(r"^(\d+)\s+\+\s+\d+\s+(.+)$", line)
        if not match:
            continue
        count = int(match.group(1))
        label = match.group(2).split(" (", 1)[0]
        counts[label] = count
        pct = re.search(r"\(([0-9.]+)%", match.group(2))
        if pct:
            counts[label + "_pct"] = float(pct.group(1))
    return counts


def idxstats_total(samtools: str, bam: Path) -> int:
    text = run([samtools, "idxstats", str(bam)]).stdout
    total = 0
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) >= 4:
            total += int(fields[2]) + int(fields[3])
    return total


def identify_bam(bam: Path, dedup_root: Path) -> tuple[str, str, str]:
    relative = bam.relative_to(dedup_root)
    branch = relative.parts[0]
    match = re.match(r"^(Zambia0[1-8])\.([^.]+)\.Library1\.dedup\.bam$", bam.name)
    if not match:
        raise ValueError(f"Unexpected final BAM name: {bam}")
    sample, read_type = match.groups()
    return sample, branch, read_type


def task(args: argparse.Namespace) -> None:
    bam_list = args.bam_list.resolve()
    dedup_root = args.dedup_root.resolve()
    task_dir = args.task_dir.resolve()
    task_dir.mkdir(parents=True, exist_ok=True)
    paths = [Path(line.strip()) for line in bam_list.read_text().splitlines() if line.strip()]
    if args.task_id < 1 or args.task_id > len(paths):
        raise IndexError(f"Task {args.task_id} is outside the BAM list (n={len(paths)})")
    bam = paths[args.task_id - 1]
    if not bam.is_absolute():
        bam = dedup_root / bam
    bam = bam.resolve()
    if dedup_root not in bam.parents:
        raise ValueError(f"BAM is outside the expected final-output directory: {bam}")
    sample, branch, read_type = identify_bam(bam, dedup_root)
    if not bam.is_file() or bam.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty BAM: {bam}")

    row = {field: "" for field in FIELDS}
    row.update(
        task_id=args.task_id,
        sample=sample,
        branch=branch,
        read_type=read_type,
        bam_path=str(bam),
        size_gib=f"{bam.stat().st_size / 1024**3:.3f}",
        qc_status="FAIL",
        qc_message="",
    )
    problems: list[str] = []
    summary_path = Path(str(bam) + ".summary.txt")
    try:
        run([args.samtools, "quickcheck", "-v", str(bam)])
        index_candidates = [Path(str(bam) + ".bai"), bam.with_suffix(".bai"), Path(str(bam) + ".csi"), bam.with_suffix(".csi")]
        if not any(index.is_file() and index.stat().st_size > 0 for index in index_candidates):
            problems.append("missing or empty BAM index")

        if not summary_path.is_file():
            problems.append("missing duplicate-removal summary")
            before = None
            removed = None
            after_summary = None
            remaining_summary = None
        else:
            summary = parse_key_value(summary_path)
            before = int(summary["records_before"])
            removed = int(summary["duplicate_records_removed"])
            after_summary = int(summary["records_after"])
            remaining_summary = int(summary["duplicate_flagged_records_remaining"])
            row["records_before"] = before
            row["duplicate_records_removed_in_filter"] = removed
            row["records_after_summary"] = after_summary
            row["duplicate_flagged_records_remaining"] = remaining_summary

        flagstat = run([args.samtools, "flagstat", "-@", "1", str(bam)]).stdout
        (task_dir / f"flagstat_{args.task_id:02d}.txt").write_text(flagstat)
        counts = parse_flagstat(flagstat)
        total_flagstat = int(counts["in total"])
        duplicates = int(counts.get("duplicates", 0))
        row["records_after_flagstat"] = total_flagstat
        row["primary_records"] = int(counts.get("primary", 0))
        row["primary_mapped"] = int(counts.get("primary mapped", 0))
        row["primary_mapping_rate_pct"] = counts.get("primary mapped_pct", "")
        row["properly_paired"] = int(counts.get("properly paired", 0))
        row["duplicate_flagged_records_remaining"] = duplicates
        if duplicates != 0:
            problems.append(f"flagstat reports {duplicates} duplicate-flagged records")
        if remaining_summary is not None and remaining_summary != 0:
            problems.append(f"removal summary reports {remaining_summary} duplicate-flagged records remaining")
        if after_summary is not None and total_flagstat != after_summary:
            problems.append(f"record-count mismatch: summary={after_summary}, flagstat={total_flagstat}")
        if before is not None and removed is not None and after_summary is not None and before - removed != after_summary:
            problems.append(f"removal arithmetic mismatch: {before} - {removed} != {after_summary}")

        if any(index.is_file() and index.stat().st_size > 0 for index in index_candidates):
            total_idxstats = idxstats_total(args.samtools, bam)
            row["records_after_idxstats"] = total_idxstats
            if total_idxstats != total_flagstat:
                problems.append(f"BAM/index record-count mismatch: idxstats={total_idxstats}, flagstat={total_flagstat}")
        else:
            row["records_after_idxstats"] = "NA"

        if read_type in {"collapsed", "merged", "collapsed_truncated"}:
            row["cleanup_method"] = "PALEOMIX rmdup_collapsed before samtools -F 0x400 verification"
        else:
            row["cleanup_method"] = "samtools markdup followed by samtools view -F 0x400"

        row["qc_status"] = "PASS" if not problems else "FAIL"
        row["qc_message"] = "; ".join(problems) if problems else "quickcheck, flagstat, index, and removal-summary checks passed"
    except Exception as error:
        problems.append(str(error))
        row["qc_status"] = "FAIL"
        row["qc_message"] = "; ".join(problems)

    task_file = task_dir / f"task_{args.task_id:02d}.tsv"
    with task_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print(f"QC {row['qc_status']} task={args.task_id} sample={sample} branch={branch} read_type={read_type}: {row['qc_message']}", flush=True)
    if problems:
        raise SystemExit(1)


def aggregate(args: argparse.Namespace) -> None:
    task_dir = args.task_dir.resolve()
    out_dir = args.out_dir.resolve()
    task_files = sorted(task_dir.glob("task_*.tsv"))
    if len(task_files) != args.expected:
        raise ValueError(f"Expected {args.expected} task TSVs, found {len(task_files)} in {task_dir}")
    rows = []
    for path in task_files:
        with path.open(newline="") as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    task_ids = sorted(int(row["task_id"]) for row in rows)
    if task_ids != list(range(1, args.expected + 1)):
        raise ValueError(f"Task IDs are incomplete or duplicated: {task_ids}")
    failures = [row for row in rows if row["qc_status"] != "PASS"]
    if failures:
        raise ValueError(f"{len(failures)} BAM QC task(s) failed; inspect the per-task TSVs")
    out_dir.mkdir(parents=True, exist_ok=True)

    per_bam = out_dir / "pecnerova_zambia_dedup_qc_by_bam.tsv"
    with per_bam.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda row: (row["branch"], row["sample"], row["read_type"])))

    flagstat_dir = out_dir / "flagstat"
    flagstat_dir.mkdir(parents=True, exist_ok=True)
    for path in sorted(task_dir.glob("flagstat_*.txt")):
        shutil.copy2(path, flagstat_dir / path.name)

    groups: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault((row["branch"], row["read_type"]), []).append(row)
    summary_fields = [
        "branch", "read_type", "n_bams", "n_qc_pass", "total_records", "primary_records",
        "primary_mapped", "weighted_primary_mapping_rate_pct", "properly_paired_records",
        "duplicate_flagged_records_remaining", "duplicate_records_removed_in_filter", "total_bam_gib",
    ]
    cohort = out_dir / "pecnerova_zambia_dedup_qc_by_branch_readtype.tsv"
    with cohort.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for (branch, read_type), group in sorted(groups.items()):
            primary = sum(int(row["primary_records"]) for row in group)
            mapped = sum(int(row["primary_mapped"]) for row in group)
            writer.writerow({
                "branch": branch,
                "read_type": read_type,
                "n_bams": len(group),
                "n_qc_pass": sum(row["qc_status"] == "PASS" for row in group),
                "total_records": sum(int(row["records_after_flagstat"]) for row in group),
                "primary_records": primary,
                "primary_mapped": mapped,
                "weighted_primary_mapping_rate_pct": f"{100 * mapped / primary:.5f}" if primary else "NA",
                "properly_paired_records": sum(int(row["properly_paired"]) for row in group),
                "duplicate_flagged_records_remaining": sum(int(row["duplicate_flagged_records_remaining"]) for row in group),
                "duplicate_records_removed_in_filter": sum(int(row["duplicate_records_removed_in_filter"]) for row in group),
                "total_bam_gib": f"{sum(float(row['size_gib']) for row in group):.3f}",
            })

    report = out_dir / "README.md"
    report.write_text(
        "# Zambia Pečnerová-track duplicate-removed BAM QC\n\n"
        f"Validated {len(rows)} BAMs from the eight focal Zambia samples. All per-BAM checks passed.\n\n"
        "Checks included `samtools quickcheck`, `samtools flagstat`, indexed `samtools idxstats`, "
        "and consistency checks against the duplicate-removal summary. The final BAMs contain zero "
        "duplicate-flagged records. Merged/collapsed reads were processed by PALEOMIX `rmdup_collapsed` "
        "before the final `samtools -F 0x400` verification; paired reads were marked and then physically filtered.\n\n"
        "Files: `pecnerova_zambia_dedup_qc_by_bam.tsv`, `pecnerova_zambia_dedup_qc_by_branch_readtype.tsv`, "
        "and one `flagstat/flagstat_XX.txt` file per BAM. BAM data remain in project storage and are not included in Git.\n"
    )
    print(f"Wrote {per_bam}")
    print(f"Wrote {cohort}")
    print(f"Wrote {report}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    check = subparsers.add_parser("task")
    check.add_argument("--bam-list", type=Path, required=True)
    check.add_argument("--dedup-root", type=Path, required=True)
    check.add_argument("--task-dir", type=Path, required=True)
    check.add_argument("--task-id", type=int, required=True)
    check.add_argument("--samtools", default="samtools")
    check.set_defaults(func=task)

    agg = subparsers.add_parser("aggregate")
    agg.add_argument("--task-dir", type=Path, required=True)
    agg.add_argument("--out-dir", type=Path, required=True)
    agg.add_argument("--expected", type=int, default=40)
    agg.set_defaults(func=aggregate)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr, flush=True)
        raise SystemExit(1)
