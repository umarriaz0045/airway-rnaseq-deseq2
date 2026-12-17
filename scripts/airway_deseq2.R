# =============================================================================
# RNA-seq differential expression + GO/KEGG enrichment (airway dataset)
# -----------------------------------------------------------------------------
# Practice project on the Bioconductor `airway` TUTORIAL dataset
# (airway smooth muscle cells, dexamethasone treated vs untreated, 8 samples).
# This is NOT my own experiment.
#
# Tools: DESeq2, pheatmap, clusterProfiler, org.Hs.eg.db
#
# How to run:
#   1. Open R in the project folder (or setwd("path/to/project")).
#   2. source("scripts/airway_deseq2.R")   # or run the file top to bottom
#   Needs internet for the KEGG section (set RUN_KEGG <- FALSE to skip it).
#
# Outputs:
#   figures/  -> PNG plots
#   results/  -> CSV tables + session_info.txt
# =============================================================================


# ---- 0. Settings -------------------------------------------------------------
PADJ_CUTOFF <- 0.05   # adjusted p-value cutoff
LFC_CUTOFF  <- 1      # |log2 fold change| cutoff (1 = 2-fold)
MIN_COUNTS  <- 10     # drop genes with fewer total reads than this
RUN_KEGG    <- TRUE   # KEGG needs internet

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)


# ---- 1. Packages -------------------------------------------------------------
# One-time install (run manually if a package is missing):
#   install.packages("BiocManager")
#   BiocManager::install(c("airway", "DESeq2", "pheatmap",
#                          "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler"))

suppressPackageStartupMessages({
  library(airway)
  library(DESeq2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
})


# ---- 2. Helper functions -----------------------------------------------------
# Save any plot (base R, ggplot or pheatmap) to a PNG file.
save_plot <- function(file, code, width = 2000, height = 1600) {
  png(file, width = width, height = height, res = 300)
  on.exit(dev.off())
  p <- code
  if (inherits(p, "ggplot")) print(p)
}

# Save an enrichment dotplot + CSV, but skip quietly if nothing was enriched.
save_enrichment <- function(x, name, top = 15) {
  n <- if (is.null(x)) 0 else nrow(as.data.frame(x))
  cat(sprintf("%-22s %d enriched terms\n", name, n))
  if (n == 0) return(invisible(NULL))
  write.csv(as.data.frame(x), file.path("results", paste0(name, "_results.csv")))
  save_plot(file.path("figures", paste0(name, "_dotplot.png")),
            dotplot(x, showCategory = top), width = 2400, height = 2000)
}


# ---- 3. Load data ------------------------------------------------------------
data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")   # untreated = control
print(colData(airway))
cat("Genes x samples:", dim(airway), "\n")


# ---- 4. DESeq2 (design: cell line + treatment) -------------------------------
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) >= MIN_COUNTS, ]
cat("Genes kept after filtering:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"))

summary(res)                      # default cutoff: padj < 0.1
summary(res, alpha = PADJ_CUTOFF) # padj < 0.05


# ---- 5. Significant genes ----------------------------------------------------
sig <- subset(res, padj < PADJ_CUTOFF & abs(log2FoldChange) > LFC_CUTOFF)
cat("padj < 0.05 only:                    ", sum(res$padj < PADJ_CUTOFF, na.rm = TRUE), "\n")
cat("padj
