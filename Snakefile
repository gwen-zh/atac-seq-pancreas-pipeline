"""
ATAC-seq Pancreas Pipeline — Snakemake Workflow
================================================
Runs all 6 tasks end-to-end on Bridges-2 HPC.

Run locally (dry-run):
    snakemake -n --configfile config/config.yaml

Run on SLURM:
    snakemake --configfile config/config.yaml \
              --profile slurm/ \
              --jobs 20
"""

configfile: "config/config.yaml"

SPECIES = ["human", "mouse"]
PEAK_SETS = ["shared", "human_only", "mouse_only"]
GO_ONTS   = config["go_ont"]

# ======================================================================
rule all:
    input:
        # Task 1 — QC
        expand("results/qc/{sp}_qc_summary.tsv", sp=SPECIES),
        # Task 2 — Liftover
        "results/liftover/human_peaks_in_mm10.bed",
        "results/liftover/mouse_peaks_in_hg38.bed",
        "results/liftover/human_conserved_peaks.bed",
        # Task 3 — Comparison
        "results/compare/peak_overlap_summary.tsv",
        "results/compare/peak_overlap_venn.png",
        # Task 4 — GO enrichment
        expand("results/go/{sp}_{ps}_{ont}_go_results.tsv",
               sp=SPECIES, ps=PEAK_SETS, ont=GO_ONTS),
        # Task 5 — Enhancer / Promoter
        expand("results/enhancer_promoter/{sp}_classification_summary.tsv", sp=SPECIES),
        # Task 6 — TF motifs
        expand("results/tf_motif/{sp}_enhancer_vs_promoter_tf.png", sp=SPECIES),


# ======================================================================
# Task 1 — Evaluate QC
# ======================================================================
rule evaluate_qc:
    output:
        tsv = "results/qc/{species}_qc_summary.tsv",
        png = "results/qc/{species}_qc_metrics.png",
    log:
        "logs/qc_{species}.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        python scripts/01_qc/evaluate_qc.py \
            --config config/config.yaml \
            --species {wildcards.species} \
            --outdir results/qc \
            > {log} 2>&1
        """


# ======================================================================
# Task 2 — Liftover peaks across species
# ======================================================================
rule liftover_peaks:
    input:
        expand("results/qc/{sp}_qc_summary.tsv", sp=SPECIES),   # after QC
    output:
        h2m      = "results/liftover/human_peaks_in_mm10.bed",
        m2h      = "results/liftover/mouse_peaks_in_hg38.bed",
        conserved= "results/liftover/human_conserved_peaks.bed",
    log:
        "logs/liftover.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        "bash scripts/02_liftover/liftover_peaks.sh config/config.yaml > {log} 2>&1"


# ======================================================================
# Task 3 — Compare peaks between species
# ======================================================================
rule compare_peaks:
    input:
        h2m = "results/liftover/mouse_peaks_in_hg38.bed",
    output:
        summary = "results/compare/peak_overlap_summary.tsv",
        venn    = "results/compare/peak_overlap_venn.png",
    log:
        "logs/compare.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        python scripts/03_compare/compare_peaks.py \
            --config config/config.yaml \
            --outdir results/compare \
            > {log} 2>&1
        """


# ======================================================================
# Task 4 — GO enrichment
# ======================================================================
rule go_enrichment:
    input:
        "results/compare/peak_overlap_summary.tsv",
    output:
        "results/go/{species}_{peak_set}_{ont}_go_results.tsv",
    log:
        "logs/go_{species}_{peak_set}_{ont}.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        Rscript scripts/04_go_enrichment/go_enrichment.R \
            --config config/config.yaml \
            --species {wildcards.species} \
            --peak_set {wildcards.peak_set} \
            --outdir results/go \
            > {log} 2>&1
        """


# ======================================================================
# Task 5 — Classify peaks as enhancers or promoters
# ======================================================================
rule classify_peaks:
    input:
        "results/compare/peak_overlap_summary.tsv",
    output:
        summary  = "results/enhancer_promoter/{species}_classification_summary.tsv",
        enh_bed  = "results/enhancer_promoter/{species}_enhancer_peaks.bed",
        prom_bed = "results/enhancer_promoter/{species}_promoter_peaks.bed",
    log:
        "logs/classify_{species}.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        python scripts/05_enhancer_promoter/classify_peaks.py \
            --config config/config.yaml \
            --species {wildcards.species} \
            --outdir results/enhancer_promoter \
            > {log} 2>&1
        """


# ======================================================================
# Task 6a — Run FIMO for each peak set
# ======================================================================
TF_PEAK_SETS = ["all", "shared", "human_only", "mouse_only", "enhancer", "promoter"]

rule run_fimo:
    input:
        lambda wc: (
            "results/enhancer_promoter/{species}_enhancer_peaks.bed".format(**wc)
            if wc.peak_set in ["enhancer", "promoter"]
            else "results/compare/peak_overlap_summary.tsv"
        ),
    output:
        "results/tf_motif/{species}_{peak_set}_tf_summary.tsv",
    log:
        "logs/fimo_{species}_{peak_set}.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        bash scripts/06_tf_motif/run_fimo.sh \
            config/config.yaml \
            {wildcards.species} \
            {wildcards.peak_set} \
            > {log} 2>&1
        """


# ======================================================================
# Task 6b — Visualize TF enrichment
# ======================================================================
rule analyze_tf_enrichment:
    input:
        expand("results/tf_motif/{{species}}_{ps}_tf_summary.tsv",
               ps=TF_PEAK_SETS),
    output:
        "results/tf_motif/{species}_enhancer_vs_promoter_tf.png",
    log:
        "logs/tf_enrichment_{species}.log",
    conda:
        "envs/atac_env.yaml"
    shell:
        """
        python scripts/06_tf_motif/analyze_tf_enrichment.py \
            --config config/config.yaml \
            --species {wildcards.species} \
            --outdir results/tf_motif \
            > {log} 2>&1
        """
