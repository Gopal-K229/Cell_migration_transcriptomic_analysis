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
library(Seurat)
library(readxl)
############################################# Anchor cell ###################################################
counts <- read_csv("~/cell_migration/output_files/All_samples_3repli.csv")
counts <- as.data.frame(counts)
rownames(counts) <- counts$gene
counts$gene <- NULL
counts <- round(counts)

coldata <- data.frame(
  row.names = colnames(counts),
  condition = c("AC","AC","AC","WB","WB","WB")
)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~ condition
)

# removing noise
dds <- dds[rowSums(counts(dds)) > 10, ]
# to decide what sample set is reference.
dds$condition <- relevel(dds$condition, ref = "WB")
dds <- DESeq(dds)

# c("ColumnName", "Numerator", "Denominator")
res <- results(dds, contrast = c("condition", "AC", "WB"))


res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj), ]


res_df$significance <- "NS"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Up"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Down"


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

gsea_df <- as.data.frame(gsea_res)

n_rows <- nrow(gsea_df)
top_pathways <- gsea_df %>%
  arrange(desc(NES)) %>%
  slice(c(1:10, (n_rows-9):n_rows))


top_pathways <- gsea_df %>%
  arrange(desc(NES)) %>%
  bind_rows(
    slice_head(., n = 10),
    slice_tail(., n = 10)
  )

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


gseaplot2(gsea_res, geneSetID = 42, title = gsea_res$Description[42])
leading_edge <- gsea_res@result %>%
  filter(Description == "endosomal transport") %>%
  pull(core_enrichment) %>%
  strsplit("/") %>%
  unlist()

print(leading_edge)


########################################### Q neurobalst #####################################################

deg_data <- read_excel("~/cell_migration/data/q_neuro/media-15.xlsx", sheet = "DEG_Q.a_vs_Q.p")

# 2. Create a ranked list based on avg_log2FC
gene_list <- deg_data$avg_log2FC
names(gene_list) <- deg_data$gene_id
gene_list <- sort(gene_list, decreasing = TRUE)

# 3. Run GSEA using the KEGG or GO pathways
gsea_results <- gseGO(geneList = gene_list, 
                      OrgDb = org.Ce.eg.db, 
                      keyType = "SYMBOL", 
                      ont = "BP")

gsea_df <- as.data.frame(gsea_results)

n_rows <- nrow(gsea_df)

top_pathways <- gsea_df %>%
  arrange(desc(NES)) %>%
  bind_rows(
    slice_head(., n = 10),
    slice_tail(., n = 10)
  )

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

# 4. Visualize the "Running Sum" plot for a specific pathway like "Cell Migration"
gseaplot2(gsea_results, geneSetID = 64, title = gsea_results$Description[64])

    ############################################################################################################
linkercell <- read_csv("~/cell_migration/output_files/linker_cell/linker_pool_gene_counts.csv")

lc <- as.data.frame(linkercell)


gene_list <- lc$log2FC
names(gene_list) <- lc$gene_name

gene_list <- sort(gene_list, decreasing = TRUE)

gsea_res <- gseGO(geneList     = gene_list,
                  OrgDb        = org.Ce.eg.db,
                  keyType      = "SYMBOL", # Telling it we have gene symbols
                  ont          = "BP",     # BP = Biological Process, MF = Molecular Function
                  minGSSize    = 10,       # Minimum genes in a pathway
                  maxGSSize    = 500,      # Maximum genes in a pathway
                  pvalueCutoff = 0.05,
                  verbose      = FALSE)

gsea_df <- as.data.frame(gsea_res)

n_rows <- nrow(gsea_df)

top_pathways <- gsea_df %>%
  arrange(desc(NES)) %>%
  bind_rows(
    slice_head(., n = 10),
    slice_tail(., n = 10)
  )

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


gseaplot2(gsea_res, 
                geneSetID = 1, 
                title = gsea_res$Description[1],
                pvalue_table = TRUE)

