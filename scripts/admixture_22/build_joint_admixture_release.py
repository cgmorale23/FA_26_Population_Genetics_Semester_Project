#!/usr/bin/env python3
"""Build small, auditable ADMIXTURE results from the archived Quartz Q/CV bundle."""
import argparse
import csv
import re
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path

BRANCHES = ("adapterremoval", "fastp_merge")
COLORS = ("#F2C500", "#009E73", "#0072B2", "#CC79A7", "#E69F00", "#56B4E9")
ORDER = {("adapterremoval", 4): (0, 2, 1, 3),
         ("fastp_merge", 3): (0, 2, 1),
         ("fastp_merge", 4): (3, 1, 0, 2)}
GROUPS = (("DS", "Dzanga-Sangha"), ("LO", "Lopé"), ("KR", "Kruger"),
          ("NA", "Namib Desert"), ("QE", "QENP"), ("Zambia", "Zambia"))


def location(sample):
    return next(label for prefix, label in GROUPS if sample.startswith(prefix))


def write_tsv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cv = {}
    matrices = {}
    samples = {}
    with tarfile.open(args.archive, "r:gz") as bundle:
        for item in bundle:
            name = item.name
            if not item.isfile():
                continue
            match = re.search(r"/(adapterremoval|fastp_merge)\.branch_specific\.ldpruned\.fam$", name)
            if match:
                samples[match[1]] = [line.split()[1] for line in bundle.extractfile(item).read().decode().splitlines()]
                continue
            match = re.search(r"/(adapterremoval|fastp_merge)/(?:K([2-6])/)?rep0?(\d+)/input\.([1-6])\.Q$", name)
            if match:
                branch, k_folder, rep, k_file = match.groups()
                k = int(k_file)
                if k_folder and int(k_folder) != k:
                    raise ValueError(name)
                matrices[branch, k, int(rep)] = [[float(x) for x in line.split()]
                    for line in bundle.extractfile(item).read().decode().splitlines() if line.strip()]
                continue
            match = re.search(r"/(?:admixture_13424394|k1_13424252)_(\d+)\.out$", name)
            if match:
                task = int(match[1]); is_k1 = "k1_" in name
                branch = BRANCHES[task // (10 if is_k1 else 50)]
                k = 1 if is_k1 else 2 + task % 50 // 10
                rep = task % 10 + 1
                text = bundle.extractfile(item).read().decode()
                scores = re.findall(r"CV error \(K=(\d+)\):\s*([0-9.]+)", text)
                if len(scores) != 1 or int(scores[0][0]) != k:
                    raise ValueError(f"Expected one CV score in {name}: {scores}")
                cv[branch, k, rep] = (float(scores[0][1]), 13424252 if is_k1 else 13424394, task)

    expected = {(b, k, r) for b in BRANCHES for k in range(1, 7) for r in range(1, 11)}
    if set(cv) != expected or set(matrices) != expected:
        raise ValueError(f"Incomplete run: CV={len(cv)}, Q={len(matrices)}, expected=120")
    for (branch, k, rep), matrix in matrices.items():
        if len(samples[branch]) != 22 or len(matrix) != 22:
            raise ValueError(f"Expected 22 rows for {branch}, K={k}, rep={rep}")
        if any(len(row) != k or abs(sum(row) - 1.0) > 0.001 for row in matrix):
            raise ValueError(f"Invalid ancestry proportions for {branch}, K={k}, rep={rep}")
        qpath = args.output / "Q" / branch / f"K{k}" / f"rep{rep:02d}.Q"
        qpath.parent.mkdir(parents=True, exist_ok=True)
        qpath.write_text("\n".join(" ".join(f"{value:.8f}" for value in row)
                                    for row in matrix) + "\n")
    famdir = args.output / "input_fam"
    famdir.mkdir(exist_ok=True)
    for branch in BRANCHES:
        (famdir / f"{branch}.sample_order.txt").write_text("\n".join(samples[branch]) + "\n")

    scores = []
    summary = []
    best_rows = []
    ancestry = []
    for branch in BRANCHES:
        for k in range(1, 7):
            entries = [(rep, *cv[branch, k, rep]) for rep in range(1, 11)]
            scores.extend((branch, k, rep, score, job, task) for rep, score, job, task in entries)
            values = [row[1] for row in entries]
            winner = min(entries, key=lambda row: (row[1], row[0]))
            summary.append((branch, k, 10, f"{statistics.mean(values):.5f}",
                            f"{min(values):.5f}", f"{max(values):.5f}", winner[0]))
            best_rows.append((branch, k, winner[0], f"{winner[1]:.5f}", winner[2], winner[3]))
            if k == 1:
                continue
            order = ORDER.get((branch, k), tuple(range(k)))
            for sample, row in zip(samples[branch], matrices[branch, k, winner[0]]):
                ancestry.append((branch, k, winner[0], sample, location(sample),
                    *(f"{row[index]:.8f}" if j < k else "" for j, index in enumerate((*order, *(0 for _ in range(6-k)))))))

    write_tsv(args.output / "cv_errors_by_replicate.tsv",
              ("branch", "K", "replicate", "CV_error", "job_id", "array_task"), scores)
    write_tsv(args.output / "cv_summary.tsv",
              ("branch", "K", "replicates", "mean_CV", "min_CV", "max_CV", "best_replicate"), summary)
    write_tsv(args.output / "best_replicates.tsv",
              ("branch", "K", "replicate", "CV_error", "job_id", "array_task"), best_rows)
    write_tsv(args.output / "ancestry_best_replicate_K2-K6.tsv",
              ("branch", "K", "replicate", "sample", "location", *(f"Component_{j}" for j in range(1, 7))), ancestry)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    for branch, color in zip(BRANCHES, ("#0072B2", "#E69F00")):
        part = [r for r in summary if r[0] == branch]
        ax.errorbar([r[1] for r in part], [float(r[3]) for r in part],
            yerr=([float(r[3])-float(r[4]) for r in part],
                  [float(r[5])-float(r[3]) for r in part]),
            marker="o", capsize=3, color=color, label=branch)
    ax.set(xlabel="Number of ancestry components (K)", ylabel="ADMIXTURE CV error", xticks=range(1, 7))
    ax.legend(frameon=False); fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(args.output / f"cv_error_K1-K6.{ext}", dpi=300)
    plt.close(fig)
    for k in range(2, 7):
        fig, axes = plt.subplots(2, 1, figsize=(15, 7.5), sharex=True)
        for ax, branch in zip(axes, BRANCHES):
            lines = [r for r in ancestry if r[0] == branch and r[1] == k]
            lines.sort(key=lambda r: ([x[1] for x in GROUPS].index(r[4]), r[3]))
            bottom = [0.0] * 22
            for j in range(k):
                v = [float(r[5+j]) for r in lines]
                ax.bar(range(22), v, bottom=bottom, width=.9, color=COLORS[j], label=f"Component {j+1}")
                bottom = [a+b for a,b in zip(bottom,v)]
            last = None
            for idx, row in enumerate(lines):
                if last is not None and last != row[4]:ax.axvline(idx-.5, ls=":", color="#777", lw=.8)
                last = row[4]
            for group in dict.fromkeys(r[4] for r in lines):
                indices = [idx for idx, row in enumerate(lines) if row[4] == group]
                ax.text((indices[0]+indices[-1])/2, 1.015, group,
                        transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
            ax.set_ylim(0, 1.04);ax.set_ylabel("Ancestry proportion")
            ax.set_title(f"{branch} · best CV replicate {lines[0][2]}", loc="left", pad=34)
        axes[-1].set_xticks(range(22), [r[3] for r in lines], rotation=55, ha="right", fontsize=8)
        fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
                   bbox_to_anchor=(.5, .956), ncol=k, frameon=False)
        fig.suptitle(f"Joint-BAM hard-call ADMIXTURE · K = {k}", y=.995)
        fig.tight_layout(rect=(0, 0, 1, .88), h_pad=2.5)
        for ext in ("pdf", "png"):
            fig.savefig(args.output / f"ancestry_K{k}.{ext}", dpi=300)
        plt.close(fig)
    print(f"Wrote {args.output}: 120 CV scores; 120 validated Q files; K=2–6 figures")


if __name__ == "__main__":
    main()
