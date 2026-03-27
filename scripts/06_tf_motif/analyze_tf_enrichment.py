#!/usr/bin/env python3
"""
Task 6 (continued): Visualize TF enrichment in open chromatin regions.

Compares TF motif enrichment between:
  - Enhancers vs Promoters
  - Human-only vs Mouse-only vs Shared peaks

Usage:
    python analyze_tf_enrichment.py --config ../../config/config.yaml --species human
"""

import argparse
import os
import yaml
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def load_tf_summary(tf_dir, species, peak_set):
    path = os.path.join(tf_dir, f"{species}_{peak_set}_tf_summary.tsv")
    if not os.path.exists(path):
        print(f"  [TF] Warning: {path} not found")
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t")


def plot_top_tfs(df, title, out_path, top_n=20):
    if df.empty:
        return
    top = df.nlargest(top_n, "n_peaks")
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=top, y="motif_alt_id", x="n_peaks", ax=ax, color="#4C72B0")
    ax.set_xlabel("Number of peaks with motif hit")
    ax.set_ylabel("TF")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def compare_tf_sets(df1, df2, label1, label2, out_path):
    """
    Scatter: x=fraction of peaks in set1, y=fraction of set2.
    Points above diagonal = enriched in set2; below = enriched in set1.
    """
    merged = pd.merge(
        df1[["motif_alt_id", "n_peaks"]].rename(columns={"n_peaks": "set1"}),
        df2[["motif_alt_id", "n_peaks"]].rename(columns={"n_peaks": "set2"}),
        on="motif_alt_id", how="outer"
    ).fillna(0)

    merged["log2fc"] = np.log2((merged["set2"] + 1) / (merged["set1"] + 1))

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(merged["set1"], merged["set2"], alpha=0.5, s=15)

    # Label top differentially enriched TFs
    top_up   = merged.nlargest(5, "log2fc")
    top_down = merged.nsmallest(5, "log2fc")
    for _, row in pd.concat([top_up, top_down]).iterrows():
        ax.annotate(row["motif_alt_id"], (row["set1"], row["set2"]),
                    fontsize=7, ha="left", va="bottom")

    lim = max(merged["set1"].max(), merged["set2"].max()) * 1.05
    ax.plot([0, lim], [0, lim], "k--", lw=0.8, label="equal")
    ax.set_xlabel(f"Peak hits: {label1}")
    ax.set_ylabel(f"Peak hits: {label2}")
    ax.set_title(f"TF Motif Enrichment: {label1} vs {label2}")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  [TF] Comparison plot saved: {out_path}")
    return merged


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="../../config/config.yaml")
    parser.add_argument("--species", choices=["human", "mouse"], default="human")
    parser.add_argument("--outdir", default="../../results/tf_motif")
    args = parser.parse_args()

    cfg = load_config(args.config)
    os.makedirs(args.outdir, exist_ok=True)
    s = args.species

    # ---- Load TF summaries from each peak set -----------------------
    df_all      = load_tf_summary(args.outdir, s, "all")
    df_enh      = load_tf_summary(args.outdir, s, "enhancer")
    df_prom     = load_tf_summary(args.outdir, s, "promoter")
    df_shared   = load_tf_summary(args.outdir, s, "shared")
    df_spec     = load_tf_summary(args.outdir, s, f"{s}_only")

    # ---- Bar plots: top TFs in each category -----------------------
    for df, label in [
        (df_all,    f"{s}_all"),
        (df_enh,    f"{s}_enhancer"),
        (df_prom,   f"{s}_promoter"),
        (df_shared, f"{s}_shared"),
        (df_spec,   f"{s}_{s}_only"),
    ]:
        if not df.empty:
            plot_top_tfs(
                df,
                title=f"Top 20 TFs in {label.replace('_', ' ')} peaks",
                out_path=os.path.join(args.outdir, f"{label}_top_tfs.png")
            )
            print(f"  [TF] Bar plot saved for: {label}")

    # ---- Enhancer vs Promoter comparison ----------------------------
    if not df_enh.empty and not df_prom.empty:
        merged_ep = compare_tf_sets(
            df_prom, df_enh,
            label1="Promoter", label2="Enhancer",
            out_path=os.path.join(args.outdir, f"{s}_enhancer_vs_promoter_tf.png")
        )
        merged_ep.to_csv(
            os.path.join(args.outdir, f"{s}_enhancer_vs_promoter_log2fc.tsv"),
            sep="\t", index=False
        )

    # ---- Shared vs Species-specific comparison ---------------------
    if not df_shared.empty and not df_spec.empty:
        merged_cs = compare_tf_sets(
            df_shared, df_spec,
            label1="Conserved", label2=f"{s}-specific",
            out_path=os.path.join(args.outdir, f"{s}_conserved_vs_specific_tf.png")
        )
        merged_cs.to_csv(
            os.path.join(args.outdir, f"{s}_conserved_vs_specific_log2fc.tsv"),
            sep="\t", index=False
        )

    print(f"[TF] Analysis complete. Results in {args.outdir}/")


if __name__ == "__main__":
    main()
