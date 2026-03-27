#!/usr/bin/env python3
"""
Task 5: Compare candidate enhancers to candidate promoters.

Classifies ATAC-seq peaks into:
  - Promoters  : within ±2 kb of TSS
  - Enhancers  : open chromatin peaks NOT overlapping promoters
                 (distal regulatory elements)

Then compares properties (size, conservation, signal) between the two classes.

Usage:
    python classify_peaks.py --config ../../config/config.yaml --species human
"""

import argparse
import os
import glob
import subprocess
import yaml
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def make_promoter_bed(gtf_path, upstream, downstream, out_path):
    """
    Extract TSS positions from GTF and create a promoter BED file.
    Promoter = TSS ± upstream/downstream, strand-aware.
    """
    cmd = f"""
    awk '$3=="transcript" && $0~/gene_type "protein_coding"/' {gtf_path} | \\
    awk '{{
        split($0, a, "\\t");
        chrom=a[1]; start=a[4]-1; end=a[5]; strand=a[7];
        if (strand=="+") tss=start; else tss=end-1;
        prom_start=(tss-{upstream}<0)?0:(tss-{upstream});
        prom_end=tss+{downstream};
        print chrom"\\t"prom_start"\\t"prom_end"\\t.\\t.\\t"strand
    }}' | sort -k1,1 -k2,2n | bedtools merge -i - > {out_path}
    """
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    return out_path


def run_bedtools(cmd):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def load_bed(path):
    cols = ["chrom", "start", "end"]
    try:
        df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2],
                         names=cols, comment="#")
        df["size"] = df["end"] - df["start"]
        return df
    except Exception:
        return pd.DataFrame(columns=cols + ["size"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="../../config/config.yaml")
    parser.add_argument("--species", choices=["human", "mouse"], required=True)
    parser.add_argument("--outdir", default="../../results/enhancer_promoter")
    args = parser.parse_args()

    cfg = load_config(args.config)
    os.makedirs(args.outdir, exist_ok=True)

    atac_dir = cfg["human_atac_dir"] if args.species == "human" else cfg["mouse_atac_dir"]
    gtf = cfg["human_gtf"] if args.species == "human" else cfg["mouse_gtf"]
    upstream = cfg["promoter_upstream"]
    downstream = cfg["promoter_downstream"]

    # Find peak file
    peak_dir = os.path.join(atac_dir, "peak")
    peak_files = glob.glob(os.path.join(peak_dir, "*.narrowPeak")) + \
                 glob.glob(os.path.join(peak_dir, "*.broadPeak")) + \
                 glob.glob(os.path.join(peak_dir, "*.bed"))
    if not peak_files:
        print(f"[Classify] ERROR: No peak file found in {peak_dir}")
        return
    peak_file = peak_files[0]
    print(f"[Classify] Peak file: {peak_file}")

    # ---- Build promoter BED ----------------------------------------
    promoter_bed = os.path.join(args.outdir, f"{args.species}_promoters.bed")
    print(f"[Classify] Building promoter BED from GTF...")
    make_promoter_bed(gtf, upstream, downstream, promoter_bed)
    n_promoters = sum(1 for _ in open(promoter_bed))
    print(f"[Classify] Promoter regions: {n_promoters:,}")

    # ---- Classify peaks as promoter or enhancer --------------------
    promoter_peaks = os.path.join(args.outdir, f"{args.species}_promoter_peaks.bed")
    enhancer_peaks = os.path.join(args.outdir, f"{args.species}_enhancer_peaks.bed")

    run_bedtools(f"bedtools intersect -a {peak_file} -b {promoter_bed} -u > {promoter_peaks}")
    run_bedtools(f"bedtools intersect -a {peak_file} -b {promoter_bed} -v > {enhancer_peaks}")

    n_prom_peaks = sum(1 for _ in open(promoter_peaks))
    n_enh_peaks  = sum(1 for _ in open(enhancer_peaks))
    total        = n_prom_peaks + n_enh_peaks

    print(f"\n[Classify] === Peak Classification ===")
    print(f"  Promoter peaks:  {n_prom_peaks:>8,} ({n_prom_peaks/total*100:.1f}%)")
    print(f"  Enhancer peaks:  {n_enh_peaks:>8,} ({n_enh_peaks/total*100:.1f}%)")

    # Save summary
    summary = pd.DataFrame([
        {"class": "promoter", "count": n_prom_peaks, "fraction": n_prom_peaks/total},
        {"class": "enhancer", "count": n_enh_peaks,  "fraction": n_enh_peaks/total},
    ])
    summary.to_csv(os.path.join(args.outdir, f"{args.species}_classification_summary.tsv"),
                   sep="\t", index=False)

    # ---- Compare peak sizes ----------------------------------------
    df_prom = load_bed(promoter_peaks)
    df_enh  = load_bed(enhancer_peaks)
    df_prom["class"] = "Promoter"
    df_enh["class"]  = "Enhancer"
    df_all = pd.concat([df_prom, df_enh], ignore_index=True)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # Pie chart
    axes[0].pie([n_prom_peaks, n_enh_peaks],
                labels=["Promoter", "Enhancer"],
                autopct="%1.1f%%",
                colors=["#4C72B0", "#DD8452"])
    axes[0].set_title(f"{args.species.capitalize()} Pancreas: Peak Classification")

    # Size violin
    if not df_all.empty:
        sns.violinplot(data=df_all, x="class", y="size",
                       palette={"Promoter": "#4C72B0", "Enhancer": "#DD8452"},
                       ax=axes[1], inner="box", cut=0)
        axes[1].set_ylabel("Peak size (bp)")
        axes[1].set_title("Peak size by class")
        axes[1].set_ylim(0, df_all["size"].quantile(0.99))

    fig.suptitle(f"{args.species.capitalize()} Pancreas ATAC-seq", y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, f"{args.species}_enhancer_promoter_comparison.png"),
                dpi=150, bbox_inches="tight")
    print("[Classify] Plot saved.")

    # ---- Check conservation of enhancers vs promoters ---------------
    compare_dir = os.path.join("../../", cfg["results_dir"], "compare")
    shared_peaks = os.path.join(compare_dir, "shared_peaks.bed")
    if os.path.exists(shared_peaks):
        shared_prom = os.path.join(args.outdir, f"{args.species}_shared_promoter.bed")
        shared_enh  = os.path.join(args.outdir, f"{args.species}_shared_enhancer.bed")
        run_bedtools(f"bedtools intersect -a {promoter_peaks} -b {shared_peaks} -u > {shared_prom}")
        run_bedtools(f"bedtools intersect -a {enhancer_peaks} -b {shared_peaks} -u > {shared_enh}")
        n_sp = sum(1 for _ in open(shared_prom))
        n_se = sum(1 for _ in open(shared_enh))
        print(f"\n[Classify] Conservation:")
        print(f"  Conserved promoter peaks: {n_sp:,} / {n_prom_peaks:,} ({n_sp/n_prom_peaks*100:.1f}%)")
        print(f"  Conserved enhancer peaks: {n_se:,} / {n_enh_peaks:,}  ({n_se/n_enh_peaks*100:.1f}%)")

    print(f"[Classify] Done. Results in {args.outdir}/")


if __name__ == "__main__":
    main()
