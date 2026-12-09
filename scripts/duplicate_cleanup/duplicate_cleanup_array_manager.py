#!/usr/bin/env python3
"""Plan and run one duplicate-cleanup group per Slurm array task.

The cleanup algorithm is imported from the existing
duplicate_cleanup_all_bams.py so the array run follows the same marking logic.
Each run writes below a separate, caller-selected output root.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any


TRACKS = ("pecnerova", "library")


def load_cleanup_module(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Existing cleanup implementation not found: {path}")
    spec = importlib.util.spec_from_file_location("existing_duplicate_cleanup", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load cleanup implementation: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "branch", "bam_type", "unit", "library_group", "bam_path"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Manifest is missing required columns: {', '.join(sorted(missing))}")
        rows = [dict(row) for row in reader if row and any(row.values())]
    if not rows:
        raise ValueError(f"Manifest has no data rows: {path}")
    return rows


def input_path(root: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def plan_track(module: Any, rows: list[dict[str, str]], track: str, root: Path) -> list[dict[str, Any]]:
    groups = module.groups_for_track(rows, track)
    planned: list[dict[str, Any]] = []
    seen_output_keys: set[tuple[str, str, str, str]] = set()

    for task_id, (key, group_rows) in enumerate(sorted(groups.items()), start=1):
        sample, branch, bam_type, group = key
        output_key = (sample, branch, bam_type, group)
        if output_key in seen_output_keys:
            raise ValueError(f"Duplicate output group in {track}: {output_key}")
        seen_output_keys.add(output_key)

        total_input_bytes = 0
        normalized_rows = []
        for row in group_rows:
            resolved = input_path(root, row["bam_path"])
            if not resolved.is_file() or resolved.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty input BAM: {resolved}")
            total_input_bytes += resolved.stat().st_size
            normalized_rows.append(row)

        planned.append(
            {
                "task_id": task_id,
                "track": track,
                "sample": sample,
                "branch": branch,
                "bam_type": bam_type,
                "group": group,
                "input_count": len(normalized_rows),
                "input_bytes": total_input_bytes,
                "rows": normalized_rows,
            }
        )
    return planned


def write_plan(path: Path, records: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing plan: {path}")
    fd, temp_name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent, text=True)
    try:
        with os.fdopen(fd, "w") as handle:
            for record in records:
                handle.write(json.dumps(record, separators=(",", ":")) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp_name, path)
    except Exception:
        try:
            os.unlink(temp_name)
        except FileNotFoundError:
            pass
        raise


def command_plan(args: argparse.Namespace) -> None:
    root = args.root.resolve()
    manifest = args.manifest.resolve()
    module = load_cleanup_module(args.cleanup_script.resolve())
    rows = read_manifest(manifest)
    digest = hashlib.sha256(manifest.read_bytes()).hexdigest()
    args.plan_dir.mkdir(parents=True, exist_ok=True)

    # If any row in a sample/branch/type group lacks a library assignment,
    # withhold that entire group so the library track is not incomplete.
    incomplete_keys = {
        (r["sample"], r["branch"], r["bam_type"])
        for r in rows
        if not r.get("library_group", "").strip()
    }
    library_rows = [
        r for r in rows
        if (r["sample"], r["branch"], r["bam_type"]) not in incomplete_keys
    ]
    excluded_rows = [
        r for r in rows
        if (r["sample"], r["branch"], r["bam_type"]) in incomplete_keys
    ]

    records_by_track = {
        "pecnerova": plan_track(module, rows, "pecnerova", root),
        "library": plan_track(module, library_rows, "library", root),
    }

    print(f"Manifest rows: {len(rows)}")
    print(f"Manifest SHA256: {digest}")

    report = args.plan_dir / "library_unassigned_groups.tsv"
    fields = [
        "sample", "branch", "bam_type", "unit", "library_group",
        "bam_path", "group_status", "group_basis", "reason"
    ]
    with report.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in excluded_rows:
            record = {name: row.get(name, "") for name in fields}
            record["reason"] = (
                "Withheld the whole sample/branch/bam_type group because at least "
                "one input has blank library_group."
            )
            writer.writerow(record)

    if excluded_rows:
        print(
            f"WARNING: withheld {len(incomplete_keys)} incomplete group(s), "
            f"{len(excluded_rows)} input rows from library track; report={report}"
        )
        for sample, branch, bam_type in sorted(incomplete_keys):
            print(f"  withheld: {sample} / {branch} / {bam_type}")

    for track in TRACKS:
        records = records_by_track[track]
        plan_path = args.plan_dir / f"groups.{track}.jsonl"
        write_plan(plan_path, records)
        input_count = sum(item["input_count"] for item in records)
        largest = max((item["input_bytes"] for item in records), default=0)
        print(
            f"{track}: {len(records)} groups; {input_count} input BAM rows; "
            f"largest group's compressed inputs={largest / (1024**3):.2f} GiB; "
            f"plan={plan_path}"
        )


def read_task(plan: Path, task_id: int) -> dict[str, Any]:
    if task_id < 1:
        raise ValueError("Task IDs start at 1")
    with plan.open() as handle:
        for current, line in enumerate(handle, start=1):
            if current == task_id:
                record = json.loads(line)
                if record.get("task_id") != task_id:
                    raise ValueError(f"Task order mismatch in plan: line {task_id}")
                return record
    raise IndexError(f"Task {task_id} is beyond the end of plan {plan}")


def complete_output_state(module: Any, task: dict[str, Any], output_root: Path) -> str:
    track = task["track"]
    branch = task["branch"]
    sample = module.safe(task["sample"])
    bam_type = module.safe(task["bam_type"])
    group = module.safe(task["group"])
    out_dir = output_root / track / branch / "dup_cleanup"
    output = out_dir / f"{sample}.{bam_type}.{group}.dupmark.bam"
    index = Path(str(output) + ".bai")
    summary = Path(str(output) + ".summary.txt")
    present = [p.exists() for p in (output, index, summary)]
    if not any(present):
        return "new"
    if not all(present):
        raise FileExistsError(
            f"Partial output exists; refusing to overwrite: {output} "
            f"(BAM/index/summary present={present})"
        )
    subprocess.run(["samtools", "quickcheck", "-v", str(output)], check=True)
    return "complete"


def patch_threads(module: Any, threads: int, sort_mem: str) -> None:
    """Add explicit thread and sort-memory settings to calls in the old worker."""
    original_run = module.run
    extra_threads = max(0, threads - 1)

    def tuned_run(command, *positional, **kwargs):
        argv = list(command)
        if len(argv) >= 2 and Path(str(argv[0])).name == "samtools":
            subcommand = argv[1]
            options: list[str] = []
            if subcommand == "sort":
                if "-@" not in argv:
                    options.extend(["-@", str(extra_threads)])
                if "-m" not in argv:
                    options.extend(["-m", sort_mem])
            elif subcommand in {"merge", "fixmate", "markdup"} and "-@" not in argv:
                options.extend(["-@", str(extra_threads)])
            if options:
                argv[2:2] = options
        return original_run(argv, *positional, **kwargs)

    module.run = tuned_run


def command_run_task(args: argparse.Namespace) -> None:
    root = args.root.resolve()
    output_root = args.output_root.resolve()
    existing_track_roots = {
        root / "mapping" / "sensitivity" / "pecnerova",
        root / "mapping" / "sensitivity" / "library",
    }
    if any(output_root == old or old in output_root.parents for old in existing_track_roots):
        raise ValueError(
            "Array outputs must not be written inside the existing pecnerova/library track folders; "
            "choose the dedicated duplicate_cleanup_array/<run_id>/outputs path."
        )

    module = load_cleanup_module(args.cleanup_script.resolve())
    task = read_task(args.plan, args.task_id)
    if task["track"] != args.track:
        raise ValueError(f"Plan track {task['track']} does not match requested track {args.track}")

    paleomix = args.paleomix_bin
    if paleomix:
        module.PALEOMIX_BIN = paleomix
    os.chdir(root)

    state = complete_output_state(module, task, output_root)
    if state == "complete":
        print(
            f"SKIP complete task={args.task_id} track={args.track} "
            f"sample={task['sample']} branch={task['branch']} type={task['bam_type']} group={task['group']}",
            flush=True,
        )
        return

    if args.threads < 1:
        raise ValueError("threads must be at least 1")
    patch_threads(module, args.threads, args.sort_mem)
    print(
        f"START task={args.task_id}/{sum(1 for _ in args.plan.open())} "
        f"track={args.track} sample={task['sample']} branch={task['branch']} "
        f"type={task['bam_type']} group={task['group']} inputs={task['input_count']} "
        f"input_GiB={task['input_bytes'] / (1024**3):.2f} threads={args.threads} sort_mem={args.sort_mem} "
        f"output_root={output_root}",
        flush=True,
    )
    module.process_group(
        tuple([task["sample"], task["branch"], task["bam_type"], task["group"]]),
        task["rows"],
        args.track,
        output_root / args.track,
        True,
    )
    print(f"DONE task={args.task_id} track={args.track}", flush=True)


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan", help="Validate the manifest and write one group per array task")
    plan.add_argument("--root", type=Path, required=True)
    plan.add_argument("--manifest", type=Path, required=True)
    plan.add_argument("--cleanup-script", type=Path, required=True)
    plan.add_argument("--plan-dir", type=Path, required=True)
    plan.set_defaults(func=command_plan)

    run_task = sub.add_parser("run-task", help="Run one planned cleanup group")
    run_task.add_argument("--root", type=Path, required=True)
    run_task.add_argument("--plan", type=Path, required=True)
    run_task.add_argument("--task-id", type=int, required=True)
    run_task.add_argument("--track", choices=TRACKS, required=True)
    run_task.add_argument("--cleanup-script", type=Path, required=True)
    run_task.add_argument("--output-root", type=Path, required=True)
    run_task.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    run_task.add_argument("--sort-mem", default=os.environ.get("SORT_MEM", "4G"))
    run_task.add_argument("--paleomix-bin", default=os.environ.get("PALEOMIX_BIN", ""))
    run_task.set_defaults(func=command_run_task)
    return parser


def main() -> None:
    args = make_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
