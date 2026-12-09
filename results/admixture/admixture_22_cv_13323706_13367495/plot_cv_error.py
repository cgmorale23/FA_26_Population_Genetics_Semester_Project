#!/usr/bin/env python3
"""Plot mean ADMIXTURE CV error and replicate ranges from a summary TSV."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

BRANCH_LABELS = {
    "adapterremoval": "AdapterRemoval",
    "fastp_merge": "fastp_merge",
}
COLORS = ["#0072B2", "#E69F00"]


def read_summary(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=Path("admixture_cv_summary.tsv"))
    parser.add_argument("--out-prefix", type=Path, default=Path("admixture_cv_error_by_k"))
    parser.add_argument(
        "--title-suffix",
        default="K=1 job 13367495; K=2–6 job 13323706",
        help="Run provenance shown in the figure title.",
    )
    args = parser.parse_args()
    rows = read_summary(args.summary)
    branches = list(dict.fromkeys(row["branch"] for row in rows))
    ks = sorted({int(row["K"]) for row in rows})

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for idx, branch in enumerate(branches):
        subset = sorted((row for row in rows if row["branch"] == branch), key=lambda row: int(row["K"]))
        x = np.array([int(row["K"]) for row in subset], dtype=float)
        mean = np.array([float(row["mean_CV"]) for row in subset])
        lower = mean - np.array([float(row["min_CV"]) for row in subset])
        upper = np.array([float(row["max_CV"]) for row in subset]) - mean
        ax.errorbar(
            x,
            mean,
            yerr=np.vstack([lower, upper]),
            marker="o",
            linewidth=2,
            capsize=3,
            color=COLORS[idx % len(COLORS)],
            label=BRANCH_LABELS.get(branch, branch),
        )

    ax.set_xticks(range(1, max(ks) + 1))
    ax.set_xlim(0.75, max(ks) + 0.25)
    ax.set_xlabel("Number of ancestry components (K)")
    ax.set_ylabel("ADMIXTURE cross-validation error")
    ax.set_title(f"Cross-validation across K by preprocessing branch · {args.title_suffix}")
    ax.grid(axis="y", color="#D9DDE2", linewidth=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    replicate_counts = ", ".join(sorted({row.get("replicates", "?") for row in rows}))
    fig.text(0.01, 0.01, f"Points: mean CV error; bars: observed min–max across replicates (n={replicate_counts}).")
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out_prefix.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(args.out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(args.out_prefix.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
