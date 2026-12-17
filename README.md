# RNA-seq differential expression (airway dataset)

Practice project: DESeq2 analysis of dexamethasone-treated vs untreated airway
smooth muscle cells (8 samples), followed by GO and KEGG enrichment.

**Data:** Bioconductor `airway` package (a tutorial dataset, not my own experiment).

## Methods
- Design: `~ cell + dex` (cell line controlled as a batch effect)
- Genes with fewer than 10 total reads removed before testing
- Significant genes: padj < 0.05 and |log2FC| > 1
- GO Biological Process and KEGG enrichment with clusterProfiler, run on all,
  up-regulated and down-regulated significant genes separately

## Key results
- 1,018 significant genes (531 up, 487 down)
- Top gene: SPARCL1; known glucocorticoid target DUSP1 ranked 3rd
- PCA: PC1 (41%) separates treatment, PC2 (26%) separates cell lines
- Modelling cell line detected more genes (4,000 vs 2,694 with `~ dex`)
- GO: 412 enriched terms; KEGG: 17 pathways

## Files
- `scripts/airway_deseq2.R`: full analysis, runs top to bottom
- `figures/`: PCA, MA, volcano, heatmap, GO/KEGG dotplots
- `results/`: DE and enrichment tables, `session_info.txt`

## How to run
```r
install.packages("BiocManager")
BiocManager::install(c("airway", "DESeq2", "pheatmap",
                       "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler"))
source("scripts/airway_deseq2.R")
```
KEGG needs internet (set `RUN_KEGG <- FALSE` in the script to skip it).

## Notes
- Practice project to learn the RNA-seq workflow; results are not new findings.
- Enrichment shows association, not causation.
- Learned with guidance from an AI assistant; running the code and interpreting the results was done by me.
