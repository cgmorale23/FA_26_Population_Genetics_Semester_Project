#!/usr/bin/env python3
"""Run one duplicate-cleanup plan row with a streaming samtools pipeline."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import time


def read_task(plan: Path, task_id: int) -> dict:
    with plan.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            if line_number == task_id:
                task = json.loads(line)
                if task.get("task_id") != task_id:
                    raise ValueError(f"Plan row {task_id} has an inconsistent task_id")
                return task
    raise IndexError(f"Task {task_id} was not found in {plan}")


def run_checked(command: list[str]) -> None:
    print("COMMAND:", shlex.join(command), flush=True)
    subprocess.run(command, check=True)


def run_pipeline(commands: list[list[str]]) -> None:
    processes: list[subprocess.Popen] = []
    previous_stdout = None
    try:
        for position, command in enumerate(commands):
            print("PIPE:", shlex.join(command), flush=True)
            process = subprocess.Popen(
                command,
                stdin=previous_stdout,
                stdout=subprocess.PIPE if position < len(commands) - 1 else None,
            )
            if previous_stdout is not None:
                previous_stdout.close()
            previous_stdout = process.stdout
            processes.append(process)

        results = [process.wait() for process in processes]
        for command, code in zip(commands, results):
            if code != 0:
                raise subprocess.CalledProcessError(code, command)
    except Exception:
        for process in processes:
            if process.poll() is None:
                process.terminate()
        for process in processes:
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
        raise


def record_count_from_idxstats(samtools: str, bam: Path) -> int:
    result = subprocess.run(
        [samtools, "idxstats", str(bam)],
        check=True,
        capture_output=True,
        text=True,
    )
    total = 0
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) >= 4:
            total += int(fields[2]) + int(fields[3])
    return total


def input_count_if_indexed(samtools: str, bam: Path) -> int | None:
    candidates = [
        Path(str(bam) + ".bai"),
        bam.with_suffix(".bai"),
        Path(str(bam) + ".csi"),
        bam.with_suffix(".csi"),
    ]
    indexes = [index for index in candidates if index.is_file()]
    if not indexes or max(index.stat().st_mtime for index in indexes) < bam.stat().st_mtime:
        print(f"INPUT_COUNT_SKIPPED_NO_FRESH_INDEX: {bam}", flush=True)
        return None
    return record_count_from_idxstats(samtools, bam)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--task-id", type=int, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--sort-mem", default="4G")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--paleomix-bin", default="/N/u/xta1/Quartz/venvs/paleomix_pub2022/bin/paleomix")
    args = parser.parse_args()

    if args.threads < 4:
        raise ValueError("Use at least 4 allocated CPUs for the streaming pipeline")

    root = args.root.resolve()
    task = read_task(args.plan.resolve(), args.task_id)
    track = task["track"]
    sample = task["sample"]
    branch = task["branch"]
    bam_type = task["bam_type"]
    group = task["group"]
    inputs = []
    for row in task["rows"]:
        path = Path(row["bam_path"])
        path = path if path.is_absolute() else root / path
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty input BAM: {path}")
        inputs.append(path)

    safe = lambda value: "".join(c if c.isalnum() or c in "._-" else "_" for c in str(value)).strip("._") or "unnamed"
    output_dir = args.output_root.resolve() / track / branch / "dup_cleanup"
    output = output_dir / f"{safe(sample)}.{safe(bam_type)}.{safe(group)}.dupmark.bam"
    output_bai = Path(str(output) + ".bai")
    output_summary = Path(str(output) + ".summary.txt")
    if any(path.exists() for path in (output, output_bai, output_summary)):
        raise FileExistsError(f"Refusing to overwrite an existing test output: {output}")
    output_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"START task={args.task_id} track={track} sample={sample} branch={branch} "
        f"bam_type={bam_type} group={group} input_count={len(inputs)} "
        f"input_GiB={sum(path.stat().st_size for path in inputs) / 1024**3:.2f} "
        f"threads={args.threads} sort_mem={args.sort_mem}",
        flush=True,
    )
    for bam in inputs:
        run_checked([args.samtools, "quickcheck", "-v", str(bam)])

    input_counts = [input_count_if_indexed(args.samtools, bam) for bam in inputs]
    before = sum(input_counts) if all(count is not None for count in input_counts) else None
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=f"stream_{safe(sample)}_{args.task_id}_", dir=output_dir) as temp_name:
        temp = Path(temp_name)
        partial = temp / "output.partial.bam"

        if bam_type == "paired":
            io_extra = 1 if args.threads >= 12 else 0
            sort_extra = max(0, args.threads - 5 - 3 * io_extra)
            commands = [
                [args.samtools, "merge", "-@", str(io_extra), "-u", "-o", "-", *map(str, inputs)],
                [args.samtools, "collate", "-@", str(io_extra), "-u", "-T", str(temp / "collate"), "-O", "-"],
                [args.samtools, "fixmate", "-u", "-m", "-", "-"],
                [args.samtools, "sort", "-@", str(sort_extra), "-m", args.sort_mem, "-T", str(temp / "sort"), "-u", "-O", "BAM", "-"],
                [args.samtools, "markdup", "-@", str(io_extra), "-s", "-", str(partial)],
            ]
            run_pipeline(commands)
            method = "samtools merge -> collate -> fixmate -m -> coordinate sort -> markdup"
        elif bam_type in {"merged", "collapsed", "collapsed_truncated"}:
            sort_extra = max(1, args.threads - 3)
            coord = temp / "library.coordsort.bam"
            commands = [
                [args.samtools, "merge", "-@", "1", "-u", "-o", "-", *map(str, inputs)],
                [args.samtools, "sort", "-@", str(sort_extra), "-m", args.sort_mem, "-T", str(temp / "sort"), "-o", str(coord), "-"],
            ]
            run_pipeline(commands)
            # paleomix writes the BAM to stdout; capture it directly into the private temporary output.
            paleomix_command = [args.paleomix_bin, "rmdup_collapsed", str(coord)]
            print("COMMAND:", shlex.join(paleomix_command), flush=True)
            with partial.open("wb") as handle:
                subprocess.run(paleomix_command, check=True, stdout=handle)
            method = "samtools merge -> coordinate sort -> paleomix rmdup_collapsed"
        else:
            raise ValueError(f"Unsupported BAM type for this test script: {bam_type}")

        run_checked([args.samtools, "quickcheck", "-v", str(partial)])
        run_checked([args.samtools, "index", "-@", "2", "-o", str(temp / "output.partial.bam.bai"), str(partial)])
        after = record_count_from_idxstats(args.samtools, partial)
        if bam_type == "paired" and before is not None and before != after:
            raise RuntimeError(f"Paired markdup changed the record count: input={before}, output={after}")

        os.replace(partial, output)
        os.replace(temp / "output.partial.bam.bai", output_bai)
        elapsed = time.monotonic() - started
        summary_tmp = temp / "summary.partial.txt"
        with summary_tmp.open("w") as handle:
            handle.write(
                f"task_id\t{args.task_id}\ntrack\t{track}\nsample\t{sample}\nbranch\t{branch}\n"
                f"bam_type\t{bam_type}\ngroup\t{group}\ninput_bams\t{len(inputs)}\n"
                f"records_before\t{before if before is not None else 'NA'}\nrecords_after\t{after}\nmethod\t{method}\n"
                f"elapsed_seconds\t{elapsed:.1f}\n"
            )
        os.replace(summary_tmp, output_summary)

    print(f"DONE task={args.task_id} output={output} records_before={before if before is not None else 'NA'} records_after={after}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr, flush=True)
        raise
