# ============================================================
# 01_deseq2_airway.R
# Differential expression analysis (DESeq2) on the airway dataset.
# Comparison: dexamethasone-treated vs untreated airway smooth
# muscle cells (Himes et al., PLoS One 2014).
# ============================================================

library(airway)
library(DESeq2)
library(EnhancedVolcano)
library(pheatmap)
library(tidyverse)

# --- 1. Load the airway dataset ---
data(airway)
se <- airway
cat("Dataset dimensions (genes x samples):", dim(se), "\n")
cat("\nSample conditions:\n")
print(table(se$dex))

# --- 2. Set up DESeq2 ---
se$dex <- relevel(factor(se$dex), ref = "untrt")
dds <- DESeqDataSet(se, design = ~ cell + dex)

# Filter out very low-count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("\nGenes after low-count filter:", nrow(dds), "\n")

# --- 3. Run DESeq2 ---
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"))

cat("\n--- DESeq2 results summary ---\n")
summary(res)

# --- 4. Save the full results table ---
res_df <- as.data.frame(res) %>%
  rownames_to_column("ensembl_id") %>%
  arrange(padj)

write.csv(res_df, file = "result/deseq2_results.csv", row.names = FALSE)
cat("\nResults table saved to result/deseq2_results.csv\n")

# --- 5. Volcano plot ---
png("figures/volcano_airway.png", width = 2400, height = 1800, res = 300)
print(EnhancedVolcano(res,
                      lab = rownames(res),
                      x = 'log2FoldChange',
                      y = 'padj',
                      title = 'Airway dataset: Dexamethasone vs Untreated',
                      subtitle = 'DESeq2 differential expression',
                      pCutoff = 0.05,
                      FCcutoff = 1,
                      pointSize = 2,
                      labSize = 3))
dev.off()
cat("Volcano plot saved to figures/volcano_airway.png\n")

# --- 6. Heatmap of top 30 differentially expressed genes ---
vsd <- vst(dds, blind = FALSE)
top30 <- head(order(res$padj, decreasing = FALSE), 30)
mat <- assay(vsd)[top30, ]
mat <- mat - rowMeans(mat)

annotation_col <- data.frame(
  Treatment = colData(dds)$dex,
  CellLine  = colData(dds)$cell
)
rownames(annotation_col) <- colnames(dds)

png("figures/heatmap_top30.png", width = 2400, height = 2400, res = 300)
pheatmap(mat,
         annotation_col = annotation_col,
         show_rownames  = TRUE,
         fontsize_row   = 8,
         main           = "Top 30 differentially expressed genes")
dev.off()
cat("Heatmap saved to figures/heatmap_top30.png\n")

cat("\n--- Analysis complete ---\n")