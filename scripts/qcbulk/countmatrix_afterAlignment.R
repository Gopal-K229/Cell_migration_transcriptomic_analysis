library(rtracklayer)
library(tximport)
library(dplyr)
library(DESeq2)
gtf <- import("~/cell_migration/data/linker_cell/ref/Caenorhabditis_elegans.WBcel235.110.gtf")

tx2gene <- unique(data.frame(
  transcript_id = gtf$transcript_id,
  gene_id = gtf$gene_id
))
tx2gene <- na.omit(tx2gene)
tx2gene <- tx2gene[!is.na(tx2gene$transcript_id), ]

files<- c(
  Qcell_1= "~/cell_migration/data/qc_bulk/quants/SRR22895246_quant/quant.sf",
  Qcell_2= "~/cell_migration/data/qc_bulk/quants/SRR22895248_quant/quant.sf",
  Wtype_1= "~/cell_migration/data/qc_bulk/quants/SRR22895247_quant/quant.sf",
  Wtype_2="~/cell_migration/data/qc_bulk/quants/SRR22895259_quant/quant.sf"
)

txi <- tximport(files,
                type = "salmon",
                tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM")

counts_df <- as.data.frame(txi$counts)
counts_df %>%
  arrange(desc(Qcell_1)) %>%
  head(20)
write.csv(counts_df, "/home/csb/cell_migration/QcellBulk_counts.csv")

################################################### DESEQ ##############################################
coldata <- data.frame(
  condition = c("Qcell", "Qcell", "Wtype", "Wtype")
)
rownames(coldata) <- colnames(txi$counts)

dds <- DESeqDataSetFromTximport(
  txi,
  colData = coldata,
  design = ~ condition
)

dds <- DESeq(dds)
###################################################################################################

res <- results(dds, contrast = c("condition", "Qcell", "Wtype"))

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj), ]

res_df$significance <- "NS"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Up"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Down"

#write.csv(res_df, file = "DESeq2_results_WB_vs_AC.csv", row.names = FALSE)

# genes with P adj more less than 0.001 and log fold change more than 2
top_genes <- res_df[res_df$padj < 0.001 & abs(res_df$log2FoldChange) > 2, ]

# To remove low count gene effects on the MA plot.
#resLFC <- lfcShrink(dds, coef="condition_Qcell_vs_Wtype", type="apeglm")
# mean vs standard deviation graph
ntd <- normTransform(dds)
# variance stabilizing transformations and rLog
vsd <- vst(dds, blind=FALSE)
rld <- rlog(dds, blind=FALSE)
########################### PCA Plot ######################################################

plotPCA(vsd, intgroup = "condition") +
  #theme_minimal() +
  #geom_text_repel(aes(label = name)) +
  labs(title = "PCA")

########################### Volacano Plot ######################################################
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text_repel(data = top_genes, aes(label = gene), size = 3, max.overlaps = 20) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey")) +
  theme_minimal()+
  xlab("Log2 Fold Change (WB vs AC)") +
  ylab("-Log10 Adjusted P-value") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed")
    

