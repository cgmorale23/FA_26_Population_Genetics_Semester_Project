#!/usr/bin/env python3
"""Mark duplicates for every BAM row in a manifest, in two grouping tracks.

Tracks:
  pecnerova : pool all units for a sample/type as one library (replication track)
  library   : pool only units with the same verified library_group

The script marks duplicates and keeps all records. It never edits input BAMs.
It is dry-run by default; pass --execute to run.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shlex
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path


DEFAULT_ROOT = Path("/N/scratch/xta1/ZambiaElephants")
REQUIRED = {"sample", "branch", "bam_type", "unit", "library_group", "bam_path"}

# Five supported BAM classes. Aliases are deliberately explicit so a wrong
# read type cannot silently be sent to an inappropriate duplicate marker.
COLLAPSED_TYPES = {"merged", "collapsed", "collapsed_truncated"}
PAIRED_TYPES = {"paired"}
SINGLE_TYPES = {"singleton", "single"}
SUPPORTED_TYPES = COLLAPSED_TYPES | PAIRED_TYPES | SINGLE_TYPES
PALEOMIX_BIN = os.environ.get("PALEOMIX_BIN", "paleomix")


def run(cmd: list[str], *, stdout=None, execute: bool) -> None:
    if not execute:
        print("DRY-RUN:", shlex.join(cmd), file=sys.stderr)
        return
    subprocess.run(cmd, check=True, stdout=stdout)


def safe(value: str) -> str:
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    return value.strip("._") or "unnamed"


def read_manifest(path: Path, root: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Manifest is missing columns: {', '.join(sorted(missing))}")
        rows = []
        for line_no, raw in enumerate(reader, 2):
            row = {key: (raw.get(key) or "").strip() for key in REQUIRED}
            if not all(row[k] for k in ("sample", "branch", "bam_type", "unit", "bam_path")):
                raise ValueError(f"Line {line_no}: sample/branch/bam_type/unit/bam_path cannot be blank")
            row["bam_type"] = row["bam_type"].lower()
            if row["bam_type"] not in SUPPORTED_TYPES:
                raise ValueError(
                    f"Line {line_no}: unsupported bam_type {row['bam_type']!r}; "
                    f"use one of {', '.join(sorted(SUPPORTED_TYPES))}"
                )
            bam = Path(row["bam_path"])
            row["bam_path"] = str(bam if bam.is_absolute() else root / bam)
            if not Path(row["bam_path"]).is_file():
                raise FileNotFoundError(f"Line {line_no}: BAM not found: {row['bam_path']}")
            rows.append(row)
    if not rows:
        raise ValueError("Manifest has no BAM rows")
    return rows


def groups_for_track(rows: list[dict[str, str]], track: str):
    groups = defaultdict(list)
    for row in rows:
        if track == "library" and not row["library_group"]:
            raise ValueError(
                f"{row['sample']} / {row['branch']} / {row['unit']}: "
                "library_group is blank; fill it with a verified prep group before library track"
            )
        group = "Library1" if track == "pecnerova" else row["library_group"]
        key = (row["sample"], row["branch"], row["bam_type"], group)
        groups[key].append(row)
    return groups


def process_group(key, rows, track_name: str, out_root: Path, execute: bool) -> None:
    sample, branch, bam_type, group = key
    out_dir = out_root / branch / "dup_cleanup"
    output = out_dir / f"{safe(sample)}.{safe(bam_type)}.{safe(group)}.dupmark.bam"
    if output.exists() or Path(str(output) + ".bai").exists():
        raise FileExistsError(f"Output already exists; refusing to overwrite: {output}")
    inputs = [row["bam_path"] for row in rows]
    print(f"{sample}\t{branch}\t{bam_type}\t{group}\t{len(inputs)} input BAM(s)")
    if not execute:
        print("  inputs:", *inputs, sep="\n    ")
        print("  output:", output)
        return

    out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"dup_{safe(sample)}_", dir=out_dir) as tmp_name:
        tmp = Path(tmp_name)
        merged = tmp / "library.input.bam"
        marked = tmp / "library.dupmark.bam"
        run(["samtools", "merge", "-u", "-o", str(merged), *inputs], execute=True)

        if bam_type in COLLAPSED_TYPES:
            # rmdup_collapsed expects coordinate-sorted, collapsed single reads.
            coord = tmp / "library.coordsort.bam"
            run(["samtools", "sort", "-o", str(coord), str(merged)], execute=True)
            with marked.open("wb") as handle:
                run([PALEOMIX_BIN, "rmdup_collapsed", str(coord)], stdout=handle, execute=True)
        elif bam_type in PAIRED_TYPES:
            qname = tmp / "library.qname.bam"
            fixmate = tmp / "library.fixmate.bam"
            coord = tmp / "library.coordsort.bam"
            run(["samtools", "sort", "-n", "-o", str(qname), str(merged)], execute=True)
            run(["samtools", "fixmate", "-m", str(qname), str(fixmate)], execute=True)
            run(["samtools", "sort", "-o", str(coord), str(fixmate)], execute=True)
            run(["samtools", "markdup", "-s", str(coord), str(marked)], execute=True)
        else:  # singleton / single-end reads
            coord = tmp / "library.coordsort.bam"
            run(["samtools", "sort", "-o", str(coord), str(merged)], execute=True)
            run(["samtools", "markdup", "-s", str(coord), str(marked)], execute=True)

        subprocess.run(["samtools", "quickcheck", "-v", str(marked)], check=True)
        n_before = int(subprocess.check_output(["samtools", "view", "-c", str(merged)], text=True).strip())
        n_after = int(subprocess.check_output(["samtools", "view", "-c", str(marked)], text=True).strip())
        if n_before != n_after:
            raise RuntimeError(f"Record count changed for {output}: {n_before} -> {n_after}")
        dup_count = int(subprocess.check_output(["samtools", "view", "-c", "-f", "1024", str(marked)], text=True).strip())

        tmp_bai = Path(str(marked) + ".bai")
        subprocess.run(["samtools", "index", "-o", str(tmp_bai), str(marked)], check=True)
        os.replace(marked, output)
        os.replace(tmp_bai, Path(str(output) + ".bai"))
        with Path(str(output) + ".summary.txt").open("w") as handle:
            handle.write(f"track\t{track_name}\nsample\t{sample}\nbranch\t{branch}\nbam_type\t{bam_type}\nlibrary_group\t{group}\ninput_bams\t{len(inputs)}\nrecords_before\t{n_before}\nrecords_after\t{n_after}\nduplicate_records_marked\t{dup_count}\n")
        print(f"  wrote {output} (records={n_after}; marked_duplicates={dup_count})")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True, help="TSV with one row per input BAM")
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT, help=f"Project root (default: {DEFAULT_ROOT})")
    parser.add_argument("--out-root", type=Path, default=None, help="Output root (default: ROOT/mapping/sensitivity)")
    parser.add_argument("--track", choices=("both", "pecnerova", "library"), default="both")
    parser.add_argument("--execute", action="store_true", help="Run commands; without this option, only print the plan")
    args = parser.parse_args()
    root = args.root.resolve()
    out_root = (args.out_root or root / "mapping" / "sensitivity").resolve()
    rows = read_manifest(args.manifest.resolve(), root)
    tracks = ("pecnerova", "library") if args.track == "both" else (args.track,)
    print(f"Manifest BAM rows: {len(rows)}")
    print(f"Branches: {', '.join(sorted({r['branch'] for r in rows}))}")
    print(f"BAM types: {', '.join(sorted({r['bam_type'] for r in rows}))}")
    print("Mode:", "EXECUTE" if args.execute else "DRY RUN")

    for track_name in tracks:
        print(f"\n=== track: {track_name} ===")
        groups = groups_for_track(rows, track_name)
        # Avoid any hidden cross-branch or cross-read-type merging.
        for key, group_rows in sorted(groups.items()):
            process_group(key, group_rows, track_name, out_root / track_name, args.execute)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
