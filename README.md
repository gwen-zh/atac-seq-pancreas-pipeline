# ATAC-seq Pancreas Cross-Species Pipeline

Analysis of human and mouse pancreas open chromatin data to compare regulatory elements across species.

## Project Tasks

| # | Task | Script |
|---|------|--------|
| 1 | Evaluate ATAC-seq data quality | `scripts/01_qc/evaluate_qc.py` |
| 2 | Map open chromatin regions across species (liftOver) | `scripts/02_liftover/liftover_peaks.sh` |
| 3 | Compare open chromatin between human and mouse | `scripts/03_compare/compare_peaks.py` |
| 4 | GO enrichment — biological processes regulated by open chromatin | `scripts/04_go_enrichment/go_enrichment.R` |
| 5 | Classify peaks as enhancers vs promoters | `scripts/05_enhancer_promoter/classify_peaks.py` |
| 6 | TF motif scanning — find TFs that bind open chromatin | `scripts/06_tf_motif/run_fimo.sh` + `analyze_tf_enrichment.py` |

## Data (on Bridges-2)

```
Human ATAC-seq:    /ocean/projects/bio230007p/ikaplow/HumanAtac/pancreas/{qc,peak}/
Mouse ATAC-seq:    /ocean/projects/bio230007p/ikaplow/MouseAtac/pancreas/{qc,peak}/
Human genome:      /ocean/projects/bio230007p/ikaplow/HumanGenomeInfo/
Mouse genome:      /ocean/projects/bio230007p/ikaplow/MouseGenomeInfo/
Alignments:        /ocean/projects/bio230007p/ikaplow/Alignments/
TF motifs (CIS-BP):/ocean/projects/bio230007p/ikaplow/CIS-BP_2.00/
```

## Setup

```bash
# 1. Clone the repo
git clone <your-repo-url>
cd atac-seq-pancreas-pipeline

# 2. Create conda environment
conda env create -f envs/atac_env.yaml
conda activate atac_pipeline

# 3. Edit data paths if needed
nano config/config.yaml
```

## Running the Pipeline

### Dry run (check the DAG without executing)
```bash
snakemake -n --configfile config/config.yaml
```

### Run locally (for testing on a single node)
```bash
snakemake --configfile config/config.yaml --cores 8 --use-conda
```

### Run on Bridges-2 SLURM
```bash
bash slurm/submit.sh
# or dry-run first:
bash slurm/submit.sh --dry-run
```

### Run individual tasks manually

```bash
# Task 1 — QC
python scripts/01_qc/evaluate_qc.py --species human
python scripts/01_qc/evaluate_qc.py --species mouse

# Task 2 — Liftover
bash scripts/02_liftover/liftover_peaks.sh config/config.yaml

# Task 3 — Compare
python scripts/03_compare/compare_peaks.py

# Task 4 — GO enrichment (shared peaks, biological process)
Rscript scripts/04_go_enrichment/go_enrichment.R \
    --species human --peak_set shared

# Task 5 — Enhancer/Promoter classification
python scripts/05_enhancer_promoter/classify_peaks.py --species human

# Task 6 — TF motif scanning
bash scripts/06_tf_motif/run_fimo.sh config/config.yaml human enhancer
bash scripts/06_tf_motif/run_fimo.sh config/config.yaml human promoter
python scripts/06_tf_motif/analyze_tf_enrichment.py --species human
```

## Output Structure

```
results/
├── qc/
│   ├── human_qc_summary.tsv        # QC metrics table with pass/fail
│   ├── human_qc_metrics.png
│   ├── mouse_qc_summary.tsv
│   └── mouse_qc_metrics.png
├── liftover/
│   ├── human_peaks_in_mm10.bed     # human peaks → mm10 coords
│   ├── mouse_peaks_in_hg38.bed     # mouse peaks → hg38 coords
│   └── human_conserved_peaks.bed   # peaks surviving reciprocal liftover
├── compare/
│   ├── shared_peaks.bed
│   ├── human_only_peaks.bed
│   ├── mouse_only_peaks.bed
│   ├── peak_overlap_summary.tsv
│   ├── peak_overlap_venn.png
│   └── peak_size_distribution.png
├── go/
│   ├── human_shared_BP_go_results.tsv
│   ├── human_shared_BP_go_dotplot.png
│   └── ...
├── enhancer_promoter/
│   ├── human_enhancer_peaks.bed
│   ├── human_promoter_peaks.bed
│   ├── human_classification_summary.tsv
│   └── human_enhancer_promoter_comparison.png
└── tf_motif/
    ├── human_enhancer_tf_summary.tsv
    ├── human_promoter_tf_summary.tsv
    ├── human_enhancer_vs_promoter_tf.png
    └── human_conserved_vs_specific_tf.png
```

## Methods Summary

- **QC**: Parsed from ataqv JSON or TSV files; thresholds follow ENCODE standards (FRiP ≥ 0.2, TSS enrichment ≥ 5, NRF ≥ 0.8)
- **Liftover**: UCSC `liftOver` with `hg38↔mm10` chain files; reciprocal liftover to identify conserved peaks
- **Comparison**: `bedtools intersect` on peaks in shared coordinate space (hg38)
- **GO enrichment**: `ChIPseeker` for peak-to-gene assignment; `clusterProfiler::enrichGO` for enrichment
- **Enhancer/Promoter**: Promoters defined as ±2 kb of TSS from Gencode annotation; distal peaks = enhancers
- **TF motifs**: `FIMO` scanning CIS-BP 2.00 PWMs against peak sequences extracted with `bedtools getfasta`
