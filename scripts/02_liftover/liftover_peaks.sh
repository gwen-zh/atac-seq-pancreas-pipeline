#!/usr/bin/env bash
# Task 2: Map open chromatin regions across species using UCSC liftOver.
#
# Lifts human pancreas peaks -> mm10 coordinates AND
# mouse pancreas peaks -> hg38 coordinates.
# Peaks that cannot be lifted are written to *_unmapped.bed.
#
# Usage:
#   bash liftover_peaks.sh <config.yaml>
#
# Requires: liftOver (UCSC), bedtools, python3 (with pyyaml)

set -euo pipefail

CONFIG=${1:-../../config/config.yaml}

# Parse YAML config with python
eval "$(python3 - <<EOF
import yaml, sys
with open('$CONFIG') as f:
    c = yaml.safe_load(f)
print(f"HUMAN_ATAC={c['human_atac_dir']}")
print(f"MOUSE_ATAC={c['mouse_atac_dir']}")
print(f"CHAIN_H2M={c['chain_human_to_mouse']}")
print(f"CHAIN_M2H={c['chain_mouse_to_human']}")
print(f"RESULTS=../../{c['results_dir']}/liftover")
EOF
)"

mkdir -p "$RESULTS"

# ---- Helper: pick the merged/consensus peak file ----------------------
pick_peak_file() {
    local dir="$1/peak"
    # prefer narrowPeak > bed > any bed-like file
    for ext in narrowPeak broadPeak bed; do
        f=$(ls "$dir"/*.$ext 2>/dev/null | head -1 || true)
        if [[ -n "$f" ]]; then echo "$f"; return; fi
    done
    echo ""
}

HUMAN_PEAKS=$(pick_peak_file "$HUMAN_ATAC")
MOUSE_PEAKS=$(pick_peak_file "$MOUSE_ATAC")

echo "[Liftover] Human peaks: $HUMAN_PEAKS"
echo "[Liftover] Mouse peaks: $MOUSE_PEAKS"

# ---- 1. Human hg38 -> Mouse mm10 ------------------------------------
echo "[Liftover] Lifting human peaks to mm10..."
liftOver \
    "$HUMAN_PEAKS" \
    "$CHAIN_H2M" \
    "$RESULTS/human_peaks_in_mm10.bed" \
    "$RESULTS/human_peaks_unmapped.bed" \
    -minMatch=0.95

echo "[Liftover] Mapped: $(wc -l < "$RESULTS/human_peaks_in_mm10.bed") peaks"
echo "[Liftover] Unmapped: $(grep -c '^[^#]' "$RESULTS/human_peaks_unmapped.bed" || true) peaks"

# ---- 2. Mouse mm10 -> Human hg38 ------------------------------------
echo "[Liftover] Lifting mouse peaks to hg38..."
liftOver \
    "$MOUSE_PEAKS" \
    "$CHAIN_M2H" \
    "$RESULTS/mouse_peaks_in_hg38.bed" \
    "$RESULTS/mouse_peaks_unmapped.bed" \
    -minMatch=0.95

echo "[Liftover] Mapped: $(wc -l < "$RESULTS/mouse_peaks_in_hg38.bed") peaks"
echo "[Liftover] Unmapped: $(grep -c '^[^#]' "$RESULTS/mouse_peaks_unmapped.bed" || true) peaks"

# ---- 3. Find conserved peaks (reciprocal overlap) --------------------
echo "[Liftover] Finding conserved peaks (reciprocal liftOver)..."

# Human peaks lifted to mouse, then back to human — conserved if they overlap original
liftOver \
    "$RESULTS/human_peaks_in_mm10.bed" \
    "$CHAIN_M2H" \
    "$RESULTS/human_peaks_round_trip.bed" \
    /dev/null \
    -minMatch=0.95

bedtools intersect \
    -a "$HUMAN_PEAKS" \
    -b "$RESULTS/human_peaks_round_trip.bed" \
    -u \
    > "$RESULTS/human_conserved_peaks.bed"

echo "[Liftover] Conserved human peaks: $(wc -l < "$RESULTS/human_conserved_peaks.bed")"

echo "[Liftover] Done. Results in $RESULTS/"
