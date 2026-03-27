#!/usr/bin/env python3
"""
Task 1: Evaluate data quality of human and mouse pancreas ATAC-seq data.

Reads QC metrics from the qc/ subdirectory under each tissue folder and
produces a summary table + pass/fail calls based on ENCODE thresholds.

Usage:
    python evaluate_qc.py --config ../../config/config.yaml --species human
    python evaluate_qc.py --config ../../config/config.yaml --species mouse
"""

import argparse
import os
import glob
import json
import yaml
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def parse_ataqv_json(json_path):
    """Parse ataqv JSON output (common QC tool for ATAC-seq)."""
    with open(json_path) as f:
        data = json.load(f)
    metrics = {}
    # ataqv stores results under 'metrics' key
    if isinstance(data, list):
        data = data[0]
    m = data.get("metrics", data)
    metrics["sample"] = os.path.basename(json_path).replace(".json", "")
    metrics["total_reads"] = m.get("total_reads", m.get("hqaa", None))
    metrics["frip"] = m.get("hqaa_overlapping_peaks_percent", None)
    if metrics["frip"] and metrics["frip"] > 1:   # stored as percent
        metrics["frip"] = metrics["frip"] / 100
    metrics["tss_enrichment"] = m.get("tss_enrichment", None)
    metrics["nrf"] = m.get("nrf", None)
    metrics["percent_mito"] = m.get("percent_mitochondrial", None)
    return metrics


def parse_flagstat(flagstat_path):
    """Parse samtools flagstat output."""
    metrics = {"sample": os.path.basename(flagstat_path).replace(".flagstat", "")}
    with open(flagstat_path) as f:
        for line in f:
            if "mapped (" in line:
                metrics["mapped_reads"] = int(line.split()[0])
                break
    return metrics


def collect_qc_metrics(qc_dir):
    """Auto-detect QC file types and collect metrics."""
    records = []

    # Try ataqv JSON first
    json_files = glob.glob(os.path.join(qc_dir, "**", "*.json"), recursive=True)
    for jf in json_files:
        try:
            records.append(parse_ataqv_json(jf))
        except Exception as e:
            print(f"  Warning: could not parse {jf}: {e}")

    # Fall back to TSV/txt summary files if present
    tsv_files = glob.glob(os.path.join(qc_dir, "**", "*.tsv"), recursive=True) + \
                glob.glob(os.path.join(qc_dir, "**", "*summary*"), recursive=True)
    for tf in tsv_files:
        try:
            df = pd.read_csv(tf, sep="\t")
            # normalize column names
            df.columns = [c.lower().replace(" ", "_") for c in df.columns]
            records.extend(df.to_dict(orient="records"))
        except Exception as e:
            print(f"  Warning: could not parse {tf}: {e}")

    return pd.DataFrame(records) if records else pd.DataFrame()


def apply_qc_thresholds(df, cfg):
    """Add pass/fail columns based on ENCODE-recommended thresholds."""
    thresholds = {
        "frip": cfg["min_frip"],
        "tss_enrichment": cfg["min_tss_enrich"],
        "nrf": cfg["min_nrf"],
    }
    for col, cutoff in thresholds.items():
        if col in df.columns:
            df[f"{col}_pass"] = df[col] >= cutoff

    # Overall pass = all individual checks pass
    pass_cols = [c for c in df.columns if c.endswith("_pass")]
    if pass_cols:
        df["overall_pass"] = df[pass_cols].all(axis=1)
    return df


def plot_qc(df, out_dir, species):
    metrics = [c for c in ["frip", "tss_enrichment", "nrf", "percent_mito"] if c in df.columns]
    if not metrics:
        print("  No numeric QC columns found to plot.")
        return

    fig, axes = plt.subplots(1, len(metrics), figsize=(4 * len(metrics), 4))
    if len(metrics) == 1:
        axes = [axes]
    for ax, metric in zip(axes, metrics):
        sns.barplot(data=df, x="sample", y=metric, ax=ax)
        ax.set_title(metric)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    fig.suptitle(f"{species.capitalize()} Pancreas ATAC-seq QC", y=1.02)
    fig.tight_layout()
    out_path = os.path.join(out_dir, f"{species}_qc_metrics.png")
    fig.savefig(out_path, bbox_inches="tight", dpi=150)
    print(f"  Saved plot: {out_path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="../../config/config.yaml")
    parser.add_argument("--species", choices=["human", "mouse"], required=True)
    parser.add_argument("--outdir", default="../../results/qc")
    args = parser.parse_args()

    cfg = load_config(args.config)
    os.makedirs(args.outdir, exist_ok=True)

    atac_dir = cfg["human_atac_dir"] if args.species == "human" else cfg["mouse_atac_dir"]
    qc_dir = os.path.join(atac_dir, "qc")

    print(f"[QC] Species: {args.species}")
    print(f"[QC] Looking for QC files in: {qc_dir}")

    df = collect_qc_metrics(qc_dir)

    if df.empty:
        print("[QC] WARNING: No QC metrics found. Check QC directory path.")
        return

    df = apply_qc_thresholds(df, cfg)

    # Save summary table
    out_csv = os.path.join(args.outdir, f"{args.species}_qc_summary.tsv")
    df.to_csv(out_csv, sep="\t", index=False)
    print(f"[QC] Summary saved: {out_csv}")
    print(df.to_string(index=False))

    plot_qc(df, args.outdir, args.species)

    n_pass = df["overall_pass"].sum() if "overall_pass" in df.columns else "N/A"
    print(f"\n[QC] Samples passing all thresholds: {n_pass}/{len(df)}")


if __name__ == "__main__":
    main()
