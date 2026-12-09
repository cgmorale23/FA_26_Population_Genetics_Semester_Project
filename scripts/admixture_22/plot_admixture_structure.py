#!/usr/bin/env python3
"""Create an SVG with ADMIXTURE K=2 bars and branch-specific PLINK PCA.

Uses only Python's standard library. If PCA files do not exist, invokes PLINK.
"""

from pathlib import Path
import csv
import glob
import html
import subprocess
import sys


ROOT = Path("/N/scratch/xta1/ZambiaElephants")
JOB_ID = "13317552"
ADMIX_RUN = ROOT / "qc/popgen/admixture_22" / f"admixture_cv_{JOB_ID}"
INPUT_RUN = ROOT / "qc/popgen/admixture_22/20261127_220121_13255737"
PLINK = Path("/N/u/xta1/Quartz/tools/plink_1.9_20241022/plink")
OUTDIR = ADMIX_RUN / "plots"

BRANCHES = {
    "adapterremoval": "AdapterRemoval",
    "fastp_merge": "fastp_merge",
}
FALLBACK_BEST_REP = {"adapterremoval": 2, "fastp_merge": 3}
REGION_ORDER = ["Dzanga-Sangha", "Lopé", "Kruger", "Namib Desert", "QENP", "Zambia"]
REGION_COLORS = {
    "Dzanga-Sangha": "#4C78A8",
    "Lopé": "#F58518",
    "Kruger": "#54A24B",
    "Namib Desert": "#E45756",
    "QENP": "#B279A2",
    "Zambia": "#72B7B2",
}
COMPONENT_A = "#4C78A8"
COMPONENT_B = "#F2CF5B"


def region(sample):
    if sample.startswith("DS"):
        return "Dzanga-Sangha"
    if sample.startswith("LO"):
        return "Lopé"
    if sample.startswith("KR"):
        return "Kruger"
    if sample.startswith("NA"):
        return "Namib Desert"
    if sample.startswith("QE"):
        return "QENP"
    if sample.startswith("Zambia"):
        return "Zambia"
    return "Other"


def read_fam(path):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    return [row[1] for row in rows]


def best_replicate(branch):
    cv_path = ADMIX_RUN / "cv_error_by_run.tsv"
    if cv_path.is_file():
        best = None
        with cv_path.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("branch") == branch and row.get("K") == "2":
                    candidate = (float(row["CV_error"]), int(row["replicate"]))
                    if best is None or candidate < best:
                        best = candidate
        if best:
            return best[1]
    return FALLBACK_BEST_REP[branch]


def read_q(path, samples):
    rows = [[float(value) for value in line.split()]
            for line in path.read_text().splitlines() if line.strip()]
    if len(rows) != len(samples) or any(len(row) != 2 for row in rows):
        raise ValueError(f"Unexpected K=2 Q dimensions in {path}")
    q = {sample: row for sample, row in zip(samples, rows)}
    # Component labels are arbitrary; orient A so DS1506 is in component A.
    if q["DS1506"][0] < 0.5:
        q = {sample: [row[1], row[0]] for sample, row in q.items()}
    return q


def run_or_read_pca(branch, prefix, samples):
    outprefix = OUTDIR / "pca" / branch / "pca"
    eigenvec = Path(str(outprefix) + ".eigenvec")
    eigenval = Path(str(outprefix) + ".eigenval")
    if not (eigenvec.is_file() and eigenval.is_file()):
        if not PLINK.is_file():
            raise FileNotFoundError(f"PLINK executable not found: {PLINK}")
        outprefix.parent.mkdir(parents=True, exist_ok=True)
        n_pcs = min(len(samples) - 1, 21)
        command = [str(PLINK), "--bfile", str(prefix), "--chr-set", "27",
                   "--pca", str(n_pcs), "--out", str(outprefix)]
        print("Running:", " ".join(command))
        subprocess.run(command, check=True)

    pcs = {}
    for line in eigenvec.read_text().splitlines():
        fields = line.split()
        if fields and fields[0].lower() != "fid":
            pcs[fields[1]] = [float(value) for value in fields[2:]]
    eigenvalues = [float(line) for line in eigenval.read_text().splitlines() if line.strip()]
    if any(sample not in pcs for sample in samples):
        raise ValueError(f"Some FAM samples are missing from {eigenvec}")
    if len(eigenvalues) < 2:
        raise ValueError(f"Fewer than two PCA eigenvalues in {eigenval}")
    return pcs, eigenvalues


def ordered_samples(samples):
    return sorted(samples, key=lambda s: (REGION_ORDER.index(region(s)), s))


def esc(value):
    return html.escape(str(value), quote=True)


def svg_text(x, y, value, size=13, anchor="middle", color="#222", rotate=None, weight="normal"):
    transform = f' transform="rotate({rotate} {x} {y})"' if rotate is not None else ""
    return (f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
            f'font-family="Arial,sans-serif" font-size="{size}px" '
            f'font-weight="{weight}" fill="{color}"{transform}>{esc(value)}</text>')


def line(x1, y1, x2, y2, color="#999", width=1, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{color}" stroke-width="{width}"{d}/>')


def rect(x, y, width, height, fill, stroke="none"):
    return (f'<rect x="{x:.1f}" y="{y:.1f}" width="{width:.1f}" '
            f'height="{height:.1f}" fill="{fill}" stroke="{stroke}"/>')


def circle(x, y, radius, fill, stroke="#222"):
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="1"/>')


def make_q_panel(parts, x, y, width, branch_label, samples, q, rep):
    parts.append(svg_text(x + width / 2, y, f"{branch_label}: ADMIXTURE K=2 (replicate {rep})", 18, weight="bold"))
    left, right = x + 55, x + width - 15
    top, bottom = y + 28, y + 320
    parts.append(line(left, top, left, bottom, "#333"))
    parts.append(line(left, bottom, right, bottom, "#333"))
    for tick in (0, 0.5, 1):
        ty = bottom - tick * (bottom - top)
        parts.append(line(left - 5, ty, right, ty, "#ddd", 0.8))
        parts.append(svg_text(left - 10, ty + 4, f"{tick:.1f}", 10, anchor="end", color="#555"))
    parts.append(svg_text(x + 12, (top + bottom) / 2, "Ancestry proportion", 11, rotate=-90))

    plot_width = right - left
    step = plot_width / len(samples)
    bar_width = step * 0.78
    previous_region = None
    for i, sample in enumerate(samples):
        current_region = region(sample)
        cx = left + (i + 0.5) * step
        if previous_region is not None and current_region != previous_region:
            parts.append(line(left + i * step, top, left + i * step, bottom, "#888", 0.8, "3,3"))
        previous_region = current_region
        qa, qb = q[sample]
        h = bottom - top
        parts.append(rect(cx - bar_width / 2, bottom - qa * h, bar_width, qa * h, COMPONENT_A))
        parts.append(rect(cx - bar_width / 2, top, bar_width, qb * h, COMPONENT_B))
        parts.append(svg_text(cx, bottom + 13, sample, 8, anchor="end", rotate=-55))

    legend_y = bottom + 58
    parts.append(rect(x + width * 0.31, legend_y - 11, 12, 12, COMPONENT_A))
    parts.append(svg_text(x + width * 0.31 + 18, legend_y, "Component A", 11, anchor="start"))
    parts.append(rect(x + width * 0.58, legend_y - 11, 12, 12, COMPONENT_B))
    parts.append(svg_text(x + width * 0.58 + 18, legend_y, "Component B", 11, anchor="start"))


def make_pca_panel(parts, x, y, width, height, branch_label, samples, pcs, eigenvalues):
    total = sum(eigenvalues)
    pct1 = 100 * eigenvalues[0] / total if total else 0
    pct2 = 100 * eigenvalues[1] / total if total else 0
    parts.append(svg_text(x + width / 2, y, f"{branch_label}: PCA on branch-specific LD-pruned SNPs", 17, weight="bold"))

    plot_left, plot_right = x + 65, x + width - 125
    plot_top, plot_bottom = y + 25, y + height - 45
    xs = [pcs[s][0] for s in samples]
    ys = [pcs[s][1] for s in samples]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    xpad = (xmax - xmin) * 0.12 or 1
    ypad = (ymax - ymin) * 0.12 or 1
    xmin, xmax = xmin - xpad, xmax + xpad
    ymin, ymax = ymin - ypad, ymax + ypad

    def px(v):
        return plot_left + (v - xmin) / (xmax - xmin) * (plot_right - plot_left)

    def py(v):
        return plot_bottom - (v - ymin) / (ymax - ymin) * (plot_bottom - plot_top)

    parts.append(line(plot_left, plot_top, plot_left, plot_bottom, "#333"))
    parts.append(line(plot_left, plot_bottom, plot_right, plot_bottom, "#333"))
    if xmin < 0 < xmax:
        parts.append(line(px(0), plot_top, px(0), plot_bottom, "#ddd", 0.8))
    if ymin < 0 < ymax:
        parts.append(line(plot_left, py(0), plot_right, py(0), "#ddd", 0.8))
    parts.append(svg_text((plot_left + plot_right) / 2, plot_bottom + 23, f"PC1 ({pct1:.1f}% of computed variance)", 11))
    parts.append(svg_text(x + 16, (plot_top + plot_bottom) / 2, f"PC2 ({pct2:.1f}%)", 11, rotate=-90))

    for group in REGION_ORDER:
        group_samples = [sample for sample in samples if region(sample) == group]
        if not group_samples:
            continue
        for sample in group_samples:
            sx, sy = px(pcs[sample][0]), py(pcs[sample][1])
            parts.append(circle(sx, sy, 5, REGION_COLORS[group]))
            parts.append(svg_text(sx + 7, sy - 5, sample, 9, anchor="start"))

    legend_x, legend_y = plot_right + 15, plot_top + 8
    for i, group in enumerate(REGION_ORDER):
        if not any(region(s) == group for s in samples):
            continue
        ly = legend_y + i * 22
        parts.append(circle(legend_x + 5, ly, 5, REGION_COLORS[group]))
        parts.append(svg_text(legend_x + 16, ly + 4, group, 10, anchor="start"))


def main():
    if not ADMIX_RUN.is_dir():
        sys.exit(f"ADMIXTURE run directory not found: {ADMIX_RUN}")
    OUTDIR.mkdir(parents=True, exist_ok=True)

    width, height = 1800, 1120
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        rect(0, 0, width, height, "white"),
        svg_text(width / 2, 36, "Joint-call genetic structure: ADMIXTURE and PCA", 22, weight="bold"),
    ]

    panel_x = {"adapterremoval": 45, "fastp_merge": 930}
    panel_width = 820
    for branch, branch_label in BRANCHES.items():
        prefix = INPUT_RUN / "plink" / f"{branch}.ldpruned.uniqueid"
        fam = Path(str(prefix) + ".fam")
        for ext in ("bed", "bim", "fam"):
            if not Path(str(prefix) + f".{ext}").is_file():
                sys.exit(f"Missing PLINK input: {prefix}.{ext}")

        samples = read_fam(fam)
        order = ordered_samples(samples)
        rep = best_replicate(branch)
        qpath = ADMIX_RUN / branch / "K2" / f"rep{rep:02d}" / "input.2.Q"
        if not qpath.is_file():
            sys.exit(f"K=2 Q file not found: {qpath}")
        q = read_q(qpath, samples)

        x = panel_x[branch]
        make_q_panel(parts, x, 80, panel_width, branch_label, order, q, rep)
        pcs, eigenvalues = run_or_read_pca(branch, prefix, samples)
        make_pca_panel(parts, x, 580, panel_width, 480, branch_label, samples, pcs, eigenvalues)

    parts.append("</svg>")
    output = OUTDIR / "joint_admixture_structure.svg"
    output.write_text("\n".join(parts))
    print(f"Saved: {output}")
    print("PCA is calculated separately for each branch; coordinates are not directly comparable between panels.")


if __name__ == "__main__":
    main()
