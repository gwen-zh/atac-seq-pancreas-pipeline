#!/usr/bin/env bash
# Submit the full pipeline to Bridges-2 SLURM via Snakemake.
# Run this script from the repo root directory.
#
# Usage: bash slurm/submit.sh [--dry-run]

set -euo pipefail
DRY_RUN=${1:-""}

# Activate conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate atac_pipeline

FLAGS="--configfile config/config.yaml --profile slurm/ --jobs 20 --use-conda"
if [[ "$DRY_RUN" == "--dry-run" ]]; then
    FLAGS="$FLAGS --dry-run"
fi

snakemake $FLAGS
