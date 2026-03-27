#!/usr/bin/env bash
# Task 6: Find transcription factors that tend to bind open chromatin regions.
#
# Uses FIMO (from the MEME suite) to scan peak sequences for TF binding motifs
# from the CIS-BP 2.00 database, then summarizes enrichment.
#
# Usage:
#   bash run_fimo.sh <config.yaml> <species> <peak_set>
#   species:  human | mouse
#   peak_set: all | shared | human_only | mouse_only | enhancer | promoter
#
# Requires: fimo (MEME suite), bedtools, samtools (for faidx), python3

set -euo pipefail

CONFIG=${1:-../../config/config.yaml}
SPECIES=${2:-human}
PEAK_SET=${3:-all}

# Parse YAML
eval "$(python3 - <<EOF
import yaml
with open('$CONFIG') as f:
    c = yaml.safe_load(f)
atac = c['human_atac_dir'] if '$SPECIES' == 'human' else c['mouse_atac_dir']
genome = c['human_genome_fasta'] if '$SPECIES' == 'human' else c['mouse_genome_fasta']
print(f"ATAC_DIR={atac}")
print(f"GENOME_FA={genome}")
print(f"TF_MOTIF_DIR={c['tf_motif_dir']}")
print(f"RESULTS=../../{c['results_dir']}/tf_motif")
print(f"FIMO_PVAL={c['fimo_pvalue']}")
print(f"COMPARE_DIR=../../{c['results_dir']}/compare")
print(f"EP_DIR=../../{c['results_dir']}/enhancer_promoter")
EOF
)"

mkdir -p "$RESULTS/${SPECIES}_${PEAK_SET}"

# ---- Pick peak file based on peak_set ------------------------------
case "$PEAK_SET" in
  all)
    PEAK_BED=$(ls "$ATAC_DIR/peak/"*.narrowPeak "$ATAC_DIR/peak/"*.broadPeak \
               "$ATAC_DIR/peak/"*.bed 2>/dev/null | head -1)
    ;;
  shared|human_only|mouse_only)
    PEAK_BED="$COMPARE_DIR/${PEAK_SET}_peaks.bed"
    ;;
  enhancer)
    PEAK_BED="$EP_DIR/${SPECIES}_enhancer_peaks.bed"
    ;;
  promoter)
    PEAK_BED="$EP_DIR/${SPECIES}_promoter_peaks.bed"
    ;;
  *)
    echo "Unknown peak_set: $PEAK_SET"; exit 1
    ;;
esac

echo "[FIMO] Species: $SPECIES  Peak set: $PEAK_SET"
echo "[FIMO] Peak BED: $PEAK_BED"
echo "[FIMO] Peaks: $(wc -l < "$PEAK_BED")"

# ---- Extract peak sequences ----------------------------------------
PEAK_FA="$RESULTS/${SPECIES}_${PEAK_SET}_sequences.fa"
echo "[FIMO] Extracting sequences from genome..."
bedtools getfasta \
    -fi "$GENOME_FA" \
    -bed "$PEAK_BED" \
    -fo "$PEAK_FA" \
    -name

echo "[FIMO] Sequences extracted: $(grep -c '^>' "$PEAK_FA")"

# ---- Locate CIS-BP motif PWM file ----------------------------------
# CIS-BP 2.00 stores human/mouse motifs in species-specific directories
if [[ "$SPECIES" == "human" ]]; then
    MOTIF_DB=$(find "$TF_MOTIF_DIR" -name "*.meme" -path "*Homo_sapiens*" | head -1)
else
    MOTIF_DB=$(find "$TF_MOTIF_DIR" -name "*.meme" -path "*Mus_musculus*" | head -1)
fi

# Fallback: combined MEME file
if [[ -z "$MOTIF_DB" ]]; then
    MOTIF_DB=$(find "$TF_MOTIF_DIR" -name "*.meme" | head -1)
fi

if [[ -z "$MOTIF_DB" ]]; then
    echo "[FIMO] ERROR: No MEME motif file found in $TF_MOTIF_DIR"
    exit 1
fi
echo "[FIMO] Motif database: $MOTIF_DB"

# ---- Run FIMO -------------------------------------------------------
OUT_DIR="$RESULTS/${SPECIES}_${PEAK_SET}/fimo_out"
echo "[FIMO] Running FIMO (p-value threshold: $FIMO_PVAL)..."
fimo \
    --o "$OUT_DIR" \
    --thresh "$FIMO_PVAL" \
    --parse-genomic-coord \
    "$MOTIF_DB" \
    "$PEAK_FA"

echo "[FIMO] FIMO complete. Output: $OUT_DIR"

# ---- Summarize: which TFs have the most hits -----------------------
SUMMARY="$RESULTS/${SPECIES}_${PEAK_SET}_tf_summary.tsv"
echo "[FIMO] Summarizing TF hits..."

python3 - <<PYEOF
import pandas as pd, os

fimo_tsv = os.path.join("$OUT_DIR", "fimo.tsv")
if not os.path.exists(fimo_tsv):
    print("[FIMO] fimo.tsv not found. Check FIMO output.")
    exit()

df = pd.read_csv(fimo_tsv, sep="\t", comment="#")
if df.empty:
    print("[FIMO] No significant motif hits found.")
    exit()

# Count hits per TF motif
summary = (df.groupby(["motif_id", "motif_alt_id"])
             .agg(n_hits=("sequence_name", "count"),
                  n_peaks=("sequence_name", "nunique"),
                  mean_score=("score", "mean"),
                  min_pval=("p-value", "min"))
             .sort_values("n_peaks", ascending=False)
             .reset_index())

summary.to_csv("$SUMMARY", sep="\t", index=False)
print(f"[FIMO] Top 10 TFs by number of peaks hit:")
print(summary.head(10).to_string(index=False))
PYEOF

echo "[FIMO] Summary saved: $SUMMARY"
echo "[FIMO] Done."
