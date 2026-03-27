#!/usr/bin/env python3
"""
Task 3: Compare open chromatin regions between human and mouse pancreas.

After liftover, intersects peaks in the same coordinate space to find:
  - Shared open chromatin (conserved)
  - Human-specific open chromatin
  - Mouse-specific open chromatin

Also generates a Venn-style summary and upset plot.

Usage:
    python compare_peaks.py --config ../../config/config.yaml
"""

import argparse
import os
import yaml
import subprocess
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2   # pip install matplotlib-venn


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def run_bedtools_intersect(a, b, out, flags=""):
    cmd = f"bedtools intersect -a {a} -b {b} {flags} > {out}"
    subprocess.run(cmd, shell=True, check=True)
    return out


def count_lines(path):
    with open(path) as f:
        return sum(1 for line in f if not line.startswith("#") and line.strip())


def load_bed(path, cols=None):
    default_cols = ["chrom", "start", "end", "name", "score", "strand"]
    try:
        df = pd.read_csv(path, sep="\t", header=None, comment="#")
        df.columns = default_cols[:len(df.columns)] + [f"col{i}" for i in range(len(df.columns) - len(default_cols))]
    except Exception:
        df = pd.DataFrame()
    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="../../config/config.yaml")
    parser.add_argument("--outdir", default="../../results/compare")
    args = parser.parse_args()

    cfg = load_config(args.config)
    os.makedirs(args.outdir, exist_ok=True)

    liftover_dir = os.path.join("../../", cfg["results_dir"], "liftover")

    # Input: both species peaks projected to hg38 space
    human_peaks = os.path.join(cfg["human_atac_dir"], "peak", "")   # original hg38 peaks
    # Use glob to find the actual peak file
    import glob
    def find_peak_file(directory):
        for ext in ["narrowPeak", "broadPeak", "bed"]:
            files = glob.glob(os.path.join(directory, f"*.{ext}"))
            if files:
                return files[0]
        return None

    human_peak_file = find_peak_file(os.path.join(cfg["human_atac_dir"], "peak"))
    mouse_lifted_file = os.path.join(liftover_dir, "mouse_peaks_in_hg38.bed")

    if not human_peak_file:
        print("[Compare] ERROR: No human peak file found.")
        return
    if not os.path.exists(mouse_lifted_file):
        print("[Compare] ERROR: Mouse lifted peaks not found. Run liftover first.")
        return

    print(f"[Compare] Human peaks (hg38): {human_peak_file}")
    print(f"[Compare] Mouse peaks (lifted to hg38): {mouse_lifted_file}")

    # ---- Intersections -----------------------------------------------
    shared = os.path.join(args.outdir, "shared_peaks.bed")
    human_only = os.path.join(args.outdir, "human_only_peaks.bed")
    mouse_only = os.path.join(args.outdir, "mouse_only_peaks.bed")

    run_bedtools_intersect(human_peak_file, mouse_lifted_file, shared, "-u")
    run_bedtools_intersect(human_peak_file, mouse_lifted_file, human_only, "-v")
    run_bedtools_intersect(mouse_lifted_file, human_peak_file, mouse_only, "-v")

    n_human = count_lines(human_peak_file)
    n_mouse = count_lines(mouse_lifted_file)
    n_shared = count_lines(shared)
    n_human_only = count_lines(human_only)
    n_mouse_only = count_lines(mouse_only)

    print(f"\n[Compare] === Peak Overlap Summary ===")
    print(f"  Human peaks (hg38):          {n_human:>8,}")
    print(f"  Mouse peaks (lifted to hg38):{n_mouse:>8,}")
    print(f"  Shared:                      {n_shared:>8,}")
    print(f"  Human-only:                  {n_human_only:>8,}")
    print(f"  Mouse-only:                  {n_mouse_only:>8,}")
    print(f"  Conservation rate (human):   {n_shared/n_human*100:.1f}%")
    print(f"  Conservation rate (mouse):   {n_shared/n_mouse*100:.1f}%")

    # Save summary
    summary = pd.DataFrame([{
        "category": c, "count": v
    } for c, v in [
        ("human_total", n_human), ("mouse_total", n_mouse),
        ("shared", n_shared), ("human_only", n_human_only), ("mouse_only", n_mouse_only)
    ]])
    summary.to_csv(os.path.join(args.outdir, "peak_overlap_summary.tsv"), sep="\t", index=False)

    # ---- Venn diagram -----------------------------------------------
    fig, ax = plt.subplots(figsize=(6, 5))
    venn2(
        subsets=(n_human_only, n_mouse_only, n_shared),
        set_labels=("Human\nPancreas", "Mouse\nPancreas"),
        ax=ax
    )
    ax.set_title("Open Chromatin Regions: Human vs Mouse Pancreas\n(mouse peaks lifted to hg38)")
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "peak_overlap_venn.png"), dpi=150)
    print(f"\n[Compare] Venn diagram saved.")

    # ---- Peak size distribution comparison --------------------------
    fig2, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, (label, path) in zip(axes, [("Human", human_peak_file), ("Mouse (hg38)", mouse_lifted_file)]):
        df = load_bed(path)
        if not df.empty:
            sizes = df["end"] - df["start"]
            ax.hist(sizes, bins=50, edgecolor="white", linewidth=0.3)
            ax.set_xlabel("Peak size (bp)")
            ax.set_ylabel("Count")
            ax.set_title(f"{label} peak size distribution\nmedian={sizes.median():.0f} bp")
    fig2.tight_layout()
    fig2.savefig(os.path.join(args.outdir, "peak_size_distribution.png"), dpi=150)
    print("[Compare] Peak size distribution saved.")
    print(f"[Compare] Done. Results in {args.outdir}/")


if __name__ == "__main__":
    main()
