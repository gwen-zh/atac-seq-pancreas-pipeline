#!/usr/bin/env Rscript
# Task 4: Find biological processes regulated by open chromatin regions.
#
# Uses ChIPseeker to assign peaks to nearest genes, then clusterProfiler
# for GO enrichment analysis (BP, MF, CC).
#
# Usage:
#   Rscript go_enrichment.R --species human --peak_set shared
#   Rscript go_enrichment.R --species human --peak_set human_only
#   Rscript go_enrichment.R --species mouse --peak_set mouse_only
#
# peak_set: one of {shared, human_only, mouse_only, all}

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(ChIPseeker)
  library(clusterProfiler)
  library(ggplot2)
  library(dplyr)
})

# ---- Parse arguments -----------------------------------------------
opt_list <- list(
  make_option("--config",   default = "../../config/config.yaml"),
  make_option("--species",  default = "human"),
  make_option("--peak_set", default = "shared",
              help = "One of: shared, human_only, mouse_only, all"),
  make_option("--outdir",   default = "../../results/go")
)
opt <- parse_args(OptionParser(option_list = opt_list))

cfg <- yaml::read_yaml(opt$config)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# ---- Pick TxDb and OrgDb based on species --------------------------
if (opt$species == "human") {
  suppressPackageStartupMessages({
    library(TxDb.Hsapiens.UCSC.hg38.knownGene)
    library(org.Hs.eg.db)
  })
  txdb  <- TxDb.Hsapiens.UCSC.hg38.knownGene
  orgdb <- org.Hs.eg.db
  keytype <- "ENTREZID"
} else {
  suppressPackageStartupMessages({
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(org.Mm.eg.db)
  })
  txdb  <- TxDb.Mmusculus.UCSC.mm10.knownGene
  orgdb <- org.Mm.eg.db
  keytype <- "ENTREZID"
}

# ---- Determine input peak file -------------------------------------
compare_dir <- file.path("../../", cfg$results_dir, "compare")
human_atac  <- cfg$human_atac_dir

peak_file <- switch(opt$peak_set,
  "shared"     = file.path(compare_dir, "shared_peaks.bed"),
  "human_only" = file.path(compare_dir, "human_only_peaks.bed"),
  "mouse_only" = file.path(compare_dir, "mouse_only_peaks.bed"),
  "all"        = {
    # use original peak file
    peak_dir <- file.path(human_atac, "peak")
    peaks <- list.files(peak_dir, pattern = "\\.(narrowPeak|broadPeak|bed)$",
                        full.names = TRUE)
    if (length(peaks) == 0) stop("No peak file found in ", peak_dir)
    peaks[1]
  },
  stop("Unknown peak_set: ", opt$peak_set)
)

cat("[GO] Peak file:", peak_file, "\n")
if (!file.exists(peak_file)) stop("Peak file not found: ", peak_file)

# ---- Load peaks and annotate to nearest gene -----------------------
peaks_gr <- readPeakFile(peak_file, as = "GRanges")
cat("[GO] Number of peaks:", length(peaks_gr), "\n")

anno <- annotatePeak(
  peaks_gr,
  tssRegion = c(-cfg$promoter_upstream, cfg$promoter_downstream),
  TxDb = txdb,
  annoDb = ifelse(opt$species == "human", "org.Hs.eg.db", "org.Mm.eg.db")
)

anno_df <- as.data.frame(anno)
cat("[GO] Annotated peaks:", nrow(anno_df), "\n")

# Save annotation
anno_out <- file.path(opt$outdir,
  sprintf("%s_%s_peak_annotation.tsv", opt$species, opt$peak_set))
write.table(anno_df, anno_out, sep = "\t", quote = FALSE, row.names = FALSE)

# Pie chart of genomic feature distribution
png(file.path(opt$outdir,
  sprintf("%s_%s_annotation_pie.png", opt$species, opt$peak_set)),
  width = 800, height = 600)
plotAnnoPie(anno, main = sprintf("%s %s peaks - Genomic Feature Distribution",
  tools::toTitleCase(opt$species), opt$peak_set))
dev.off()

# ---- Extract Entrez IDs for enrichment -----------------------------
entrez_ids <- unique(na.omit(anno_df$geneId))
cat("[GO] Unique genes near peaks:", length(entrez_ids), "\n")

# Background = all genes in the genome
all_genes <- keys(orgdb, keytype = "ENTREZID")

# ---- GO enrichment for each ontology --------------------------------
for (ont in cfg$go_ont) {
  cat("[GO] Running enrichGO for ontology:", ont, "\n")

  ego <- enrichGO(
    gene          = entrez_ids,
    universe      = all_genes,
    OrgDb         = orgdb,
    keyType       = keytype,
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = cfg$go_pvalue_cutoff,
    qvalueCutoff  = cfg$go_qvalue_cutoff,
    readable      = TRUE
  )

  if (is.null(ego) || nrow(ego) == 0) {
    cat("[GO]   No significant terms for", ont, "\n")
    next
  }

  # Save results table
  result_out <- file.path(opt$outdir,
    sprintf("%s_%s_%s_go_results.tsv", opt$species, opt$peak_set, ont))
  write.table(as.data.frame(ego), result_out, sep = "\t",
              quote = FALSE, row.names = FALSE)
  cat("[GO]   Significant terms:", nrow(ego), "-> saved to", result_out, "\n")

  # Dot plot (top 20 terms)
  png(file.path(opt$outdir,
    sprintf("%s_%s_%s_go_dotplot.png", opt$species, opt$peak_set, ont)),
    width = 900, height = 700)
  p <- dotplot(ego, showCategory = 20,
               title = sprintf("%s %s peaks - GO %s", opt$species, opt$peak_set, ont))
  print(p)
  dev.off()

  # Enrichment map
  ego2 <- pairwise_termsim(ego)
  png(file.path(opt$outdir,
    sprintf("%s_%s_%s_go_emap.png", opt$species, opt$peak_set, ont)),
    width = 1000, height = 900)
  p2 <- emapplot(ego2, showCategory = 30)
  print(p2)
  dev.off()
}

cat("[GO] Done. Results in", opt$outdir, "\n")
