#!/usr/bin/env python3
"""Plot the archived joint-BAM hard-call PCA coordinates for both branches."""
import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GROUPS = (
    ("Dzanga-Sangha", "DS", "#009E73", "o"),
    ("Lopé", "LO", "#55B99A", "s"),
    ("Kruger", "KR", "#E69F00", "^"),
    ("Namib Desert", "NA", "#D3A400", "D"),
    ("QENP", "QE", "#8E44AD", "P"),
    ("Zambia", "Zambia", "#0072B2", "o"),
)
BRANCHES = ("adapterremoval", "fastp_merge")


def read_coordinates(path):
    rows = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) != 12:
            raise ValueError(f"Expected FID, IID and 10 PCs: {path}")
        fid, iid = fields[:2]
        if fid != iid or iid in rows:
            raise ValueError(f"Unexpected or repeated sample: {iid}")
        pcs = [float(value) for value in fields[2:]]
        if not all(math.isfinite(value) for value in pcs):
            raise ValueError(f"Non-finite coordinate: {iid}")
        rows[iid] = pcs[:2]
    if len(rows) != 22:
        raise ValueError(f"Expected 22 samples, found {len(rows)}: {path}")
    for iid in rows:
        if not any(iid.startswith(prefix) for _, prefix, _, _ in GROUPS):
            raise ValueError(f"Unknown sampling location: {iid}")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result_dir", type=Path)
    args = parser.parse_args()
    panels = {}
    for branch in BRANCHES:
        coordinates = read_coordinates(args.result_dir / f"{branch}.eigenvec")
        eigenvalues = [
            float(value)
            for value in (args.result_dir / f"{branch}.eigenval")
            .read_text(encoding="utf-8").split()
        ]
        if len(eigenvalues) != 10 or any(value < 0 for value in eigenvalues):
            raise ValueError(f"Unexpected eigenvalues for {branch}")
        panels[branch] = coordinates
        print(f"{branch}: 22 samples; PC1={eigenvalues[0]:.5f}; "
              f"PC2={eigenvalues[1]:.5f}")

    if set(panels[BRANCHES[0]]) != set(panels[BRANCHES[1]]):
        raise ValueError("Branches have different sample IDs")

    all_points = [
        point for coordinates in panels.values() for point in coordinates.values()
    ]
    xmin = min(point[0] for point in all_points) - 0.04
    xmax = max(point[0] for point in all_points) + 0.04
    ymin = min(point[1] for point in all_points) - 0.06
    ymax = max(point[1] for point in all_points) + 0.06

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
    for ax, branch in zip(axes, BRANCHES):
        coordinates = panels[branch]
        for label, prefix, color, marker in GROUPS:
            points = [
                coordinates[iid] for iid in coordinates if iid.startswith(prefix)
            ]
            ax.scatter(
                [point[0] for point in points],
                [point[1] for point in points],
                label=label, color=color, marker=marker, s=65,
                edgecolors="black", linewidths=0.35,
            )
        ax.axhline(0, color="#bbbbbb", linewidth=0.7, zorder=0)
        ax.axvline(0, color="#bbbbbb", linewidth=0.7, zorder=0)
        ax.set(xlim=(xmin, xmax), ylim=(ymin, ymax),
               xlabel="PC1", title=branch)
        ax.grid(alpha=0.15)
    axes[0].set_ylabel("PC2")
    fig.legend(*axes[0].get_legend_handles_labels(),
               loc="lower center", ncol=3, frameon=False)
    fig.suptitle("Joint-BAM hard-call PCA · 22 elephants")
    fig.tight_layout(rect=(0, 0.13, 1, 0.94))
    for ext in ("pdf", "png"):
        fig.savefig(args.result_dir / f"joint_bam_pca_pc1_pc2.{ext}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
