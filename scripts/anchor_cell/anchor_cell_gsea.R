library(DESeq2)
library(ggplot2)
library(ggrepel)
library(readr)
library(clusterProfiler)
library(org.Ce.eg.db)
library(enrichplot)
library(dplyr)
library("pheatmap")
library("vsn")
library("RColorBrewer")

counts <- read_csv("~/cell_migration/output_files/AC/All_samples_3repli.csv")

#########################################################   DESeq2  #############################################################

# convert to data frame and set gene names as rownames
counts <- as.data.frame(counts)
rownames(counts) <- counts$gene
counts$gene <- NULL
# roundoff the count values
counts <- round(counts)

# metadata preparation. 
coldata <- data.frame(
  row.names = colnames(counts),
  condition = c("AC","AC","AC","WB","WB","WB")
)

# object creation for the analysis with count matrix and the metadata
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~ condition
)

# removing noise
#dds <- dds[rowSums(counts(dds)) > 10, ]
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep,]
# to decide what sample set is reference.
dds$condition <- relevel(dds$condition, ref = "WB")
dds <- DESeq(dds)

# c("ColumnName", "Numerator", "Denominator")
res <- results(dds, contrast = c("condition", "AC", "WB"))


res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj), ]


res_df$significance <- "NS"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange > 0.25] <- "Up"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange < -0.25] <- "Down"

#write.csv(res_df, file = "DESeq2_results_WB_vs_AC_lfc025.csv", row.names = FALSE)

# genes with P adj more less than 0.001 and log fold change more than 2
top_genes <- res_df[res_df$padj < 0.001 & abs(res_df$log2FoldChange) > 0.58, ]

# To remove low count gene effects on the MA plot.
resLFC <- lfcShrink(dds, coef="condition_AC_vs_WB", type="apeglm")
plotMA(resLFC, ylim=c(-10,10))

# mean vs standard deviation graph
ntd <- normTransform(dds)
meanSdPlot(assay(ntd))

# variance stabilizing transformations and rLog
vsd <- vst(dds, blind=FALSE)
rld <- rlog(dds, blind=FALSE)


select <- order(rowMeans(counts(dds,normalized=TRUE)), decreasing=TRUE)[1:20]
df_clean <- as.data.frame(coldata) 
rownames(df_clean) <- colnames(assay(ntd))
df_annot <- df_clean[, "condition", drop = FALSE] 
pheatmap(assay(ntd)[select,], cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE, annotation_col = df_annot)
pheatmap(assay(rld)[select,], cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE, annotation_col = df_annot)

################################################# nice heatmap ########################################################
#top_genes <- head(order(res$padj), 200)
mat <- assay(rld)[top_genes, ]
mat <- mat - rowMeans(mat)
df <- as.data.frame(colData(dds)[, "condition", drop=FALSE])
ann_colors = list(
  condition = c(WB = "#1B9E77", AC = "#D95F02")
)
pheatmap(mat, 
         annotation_col = df, 
         annotation_colors = ann_colors,
         clustering_distance_cols = "euclidean", 
         clustering_method = "complete",
         color = colorRampPalette(c("navy", "white", "red"))(50),
         show_rownames = FALSE, # Hide gene names if there are too many
         border_color = NA,
         main = "Differential Expression: WB vs AC")
##################################################################################################################
# 1. Your custom list
top_genes <- c("hlh-2", "nhr-67", "egl-43", "fos-1", "swsn-4", "swsn-8", 
               "pbrm-1", "mcm-7", "hda-1", "rpl-31", "rpl-4", "nifk-1", 
               "sec-61", "ire-1", "xbp-1", "cdc-37", "tct-1", "cct-7", 
               "cki-1", "ina-1", "mig-10", "pat-4", "tln-1", "cdc-42", 
               "ced-10", "mig-2", "unc-34", "unc-60", "zmp-1", "zmp-3", 
               "zmp-6", "gdi-1", "wsp-1", "wve-1", "arx-2", "unc-6", 
               "unc-40", "dgn-1", "ppk-3", "snap-29", "exoc-8", 
               "ant-1.1", "fdgt-1", "fdgt-2", "trak-1", "ogt-1", "pyk-1")

# 2. Check which genes are actually in your rld object
genes_in_data <- intersect(top_genes, rownames(assay(rld)))

# 3. Print the missing genes so you know what's gone
missing_genes <- setdiff(top_genes, rownames(assay(rld)))
print("The following genes were not found in the dataset:")
print(missing_genes)

# 4. Create the matrix using ONLY the existing genes
mat <- assay(rld)[genes_in_data, ]
mat <- mat - rowMeans(mat)

# 5. Plot (Setting show_rownames = TRUE so you can see your list)
pheatmap(mat, 
         annotation_col = df, 
         annotation_colors = ann_colors,
         clustering_distance_cols = "euclidean", 
         clustering_method = "complete",
         color = colorRampPalette(c("navy", "white", "red"))(50),
         show_rownames = TRUE, 
         fontsize_row = 8,  # Smaller text to fit all names
         border_color = NA,
         main = "Differential Expression: WB vs AC")





################################################ PCA plot ########################################################
plotPCA(vsd, intgroup = "condition") +
  #theme_minimal() +
  #geom_text_repel(aes(label = name)) +
  labs(title = "PCA")

##############################################     Volano plot  ##################################################################

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
  geom_point(size = 1, alpha = 0.8) +
  #geom_text_repel(data = top_genes, aes(label = gene), size = 3, max.overlaps = 20) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey")) +
  theme_minimal()+
  xlab("Log2 Fold Change (WB vs AC)") +
  ylab("-Log10 Adjusted P-value") +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed")

############################################### gene ontology #################################
genes_of_interest <- res_df$gene[res_df$log2FoldChange > 1 & res_df$padj < 0.05]

go_enrich <- enrichGO(gene          = genes_of_interest,
                      OrgDb         = org.Ce.eg.db,
                      keyType       = "SYMBOL", # Or "ENSEMBL" depending on your row names
                      ont           = "BP",     # Biological Process
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.01,
                      qvalueCutoff  = 0.05)

dotplot(go_enrich, showCategory=20) + ggtitle("Top Biological Processes in Anchor Cell")


gene_list <- res_df$log2FoldChange
names(gene_list) <- res_df$gene
gene_list <- sort(gene_list, decreasing = TRUE)

# 2. Run GSEA using GO terms
gsea_res <- gseGO(geneList      = gene_list,
                  OrgDb         = org.Ce.eg.db,
                  keyType       = "SYMBOL",
                  ont           = "BP",
                  minGSSize     = 10,
                  maxGSSize     = 500,
                  pvalueCutoff  = 0.05,
                  verbose       = FALSE)

# 3. Plot a specific pathway (e.g., "cell migration" or "basement membrane")
gseaplot2(gsea_res, geneSetID = 26, title = gsea_res$Description[26])

go_enrich_sim <- pairwise_termsim(go_enrich)
emapplot(go_enrich_sim)



leading_edge <- gsea_res@result %>%
  filter(Description == "cell migration") %>%
  pull(core_enrichment) %>%
  strsplit("/") %>%
  unlist()

print(leading_edge)

####################################### gsea bar plot ###############################
gsea_df <- as.data.frame(gsea_res)
top_pathways <- gsea_df %>%
  arrange(desc(NES)) %>%
  slice(c(1:10, (n()-9):n())) 
top_pathways$Enriched_In <- ifelse(top_pathways$NES > 0, "Anchor Cell", "Whole Body")

ggplot(top_pathways, aes(x = reorder(Description, NES), y = NES, fill = Enriched_In)) +
  geom_bar(stat = "identity") +
  coord_flip() +  # Flip to make long GO descriptions readable
  scale_fill_manual(values = c("Whole Body" = "steelblue", "Anchor Cell" = "firebrick")) +
  theme_minimal() +
  labs(title = "GSEA",
       x = "Biological Process",
       y = "Normalized Enrichment Score (NES)") +
  theme(axis.text.y = element_text(size = 8))
##################################################################################################################



sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$condition, sep="-")
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)