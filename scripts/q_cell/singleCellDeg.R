library(Seurat)
library(readxl)
library(ggplot2)
library(ggrepel)

data_path <- "/home/csb/cell_migration/data/q_neuro/cell_ranger_output/outs/filtered_feature_bc_matrix.h5"

celegans_matrix <- Read10X_h5(data_path)
celegans_seurat <- CreateSeuratObject(
  counts = celegans_matrix, 
  project = "Celegans_scRNA", 
  min.cells = 3,      
  min.features = 100
)
celegans_seurat

celegans_mt_genes <- c("nduo-1", "nduo-2", "nduo-3", "nduo-4", "nduo-5", "nduo-6", "ctc-1", "ctc-2", "ctc-3", "ctb-1", "ndfl-4", "atp-6")
mt_features <- intersect(celegans_mt_genes, rownames(celegans_seurat))
celegans_seurat[["percent.mt"]] <- PercentageFeatureSet(celegans_seurat, features = mt_features)
VlnPlot(celegans_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

celegans_seurat <- subset(celegans_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 1800 & percent.mt < 5)

celegans_seurat <- NormalizeData(celegans_seurat)
celegans_seurat <- FindVariableFeatures(celegans_seurat, selection.method = "vst", nfeatures = 1800)
celegans_seurat <- ScaleData(celegans_seurat)
celegans_seurat <- RunPCA(celegans_seurat)
ElbowPlot(celegans_seurat)

celegans_seurat <- FindNeighbors(celegans_seurat, dims = 1:15)
celegans_seurat <- FindClusters(celegans_seurat, resolution = 0.8)

celegans_seurat <- RunUMAP(celegans_seurat, dims = 1:15)
DimPlot(celegans_seurat, reduction = "umap", label = TRUE)



q_markers <- read_excel("~/cell_migration/data/q_neuro/media-15.xlsx", sheet = "markers_all_Q_clusters")

cluster_names <- unique(q_markers$cluster)
for (name in cluster_names) {
  gene_list <- list(q_markers$gene_id[q_markers$cluster == name])
  score_name <- paste0("Score_", name)
  celegans_seurat <- AddModuleScore(
    object = celegans_seurat,
    features = gene_list,
    name = score_name
  )
  colnames(celegans_seurat@meta.data)[ncol(celegans_seurat@meta.data)] <- score_name
}

head(celegans_seurat@meta.data)


FeaturePlot(celegans_seurat, features = c("Score_Qx.pa"), cols = c("lightgrey", "blue", "red"))


##########################################################################################################
# how the module number correlate with the identified marker cluster
VlnPlot(celegans_seurat, 
        features = c("Score_Qx", "Score_Qx.paa"), 
        pt.size = 0)
VlnPlot(celegans_seurat, features = "Score_Qx.paa", group.by = "seurat_clusters")

cluster2_cells <- subset(celegans_seurat, idents = "2")
hist(cluster2_cells$Score_Qx.paa, breaks = 50, main = "Qx.paa Score in Cluster 2")
##########################################################################################################

# creating a custom module of for the subpopulation of cluster 2 based on the violin plots above

score_threshold <- 0.25 

# Create a new metadata column
celegans_seurat$custom_class <- as.character(Idents(celegans_seurat))

# Identify Qx.paa (Cluster 2 AND high score)
qx_paa_barcodes <- rownames(celegans_seurat@meta.data)[
  celegans_seurat$seurat_clusters == "2" & 
    celegans_seurat$Score_Qx.paa > score_threshold
]

# Assign the new names
celegans_seurat$custom_class[qx_paa_barcodes] <- "Qx.paa"

# Set the active identity to the new classification
Idents(celegans_seurat) <- "custom_class"

DimPlot(celegans_seurat, reduction = "umap", label = TRUE)
###################################################################################################

celegans_seurat$seurat_clusters_backup <- Idents(celegans_seurat)
Idents(celegans_seurat) <- "seurat_clusters_backup"

# Rename the specific clusters (Replace '3' and '5' with your actual cluster numbers from Step 1)
celegans_seurat <- RenameIdents(celegans_seurat, 
                                `1` = "Qx.a",
                                `2` = "Qx.pa",
                                `8` = "Qx.a")
                                #`4` = "Qx",
                               # `5` = "Qx.p",
                               # `6` = "Qx",
                               # `10` = "Qx",
                                #`0` = "Qx.ap",
                               # `3` = "Qx.ap")
                               # `7` = "Qx.ap")

# Optional: You can verify the renaming worked by plotting the UMAP again
DimPlot(celegans_seurat, reduction = "umap", label = TRUE)
#################################################################################################

deg_qx_vs_qxap <- FindMarkers(celegans_seurat, 
                              ident.1 = "Qx.pa",      # The test group (positive logFC means upregulated here)
                              ident.2 = "Qx.a",   # The reference group (negative logFC means upregulated here)
                              min.pct = 0.25,      # Gene must be expressed in at least 25% of cells in either group
                              logfc.thresholdl = 0.25)
head(deg_qx_vs_qxap)
#################################################################################################
deg_qx_vs_qxap$Gene <- rownames(deg_qx_vs_qxap)

# Reorder columns so Gene is first
deg_qx_vs_qxap <- deg_qx_vs_qxap[, c("Gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]

# Save to your output directory
write.csv(deg_qx_vs_qxap, file = "Qxpa_qxa_DEGs_lfc_025.csv", row.names = FALSE)
#################################################################################################
deg_qx_vs_qxap$diffexpressed <- "No"
# If log2FC > 0.25 and p-value < 0.05, set as "Up"
deg_qx_vs_qxap$diffexpressed[deg_qx_vs_qxap$avg_log2FC > 0.25 & deg_qx_vs_qxap$p_val_adj < 0.05] <- "Up"
# If log2FC < -0.25 and p-value < 0.05, set as "Down"
deg_qx_vs_qxap$diffexpressed[deg_qx_vs_qxap$avg_log2FC < -0.25 & deg_qx_vs_qxap$p_val_adj < 0.05] <- "Down"

# 2. Plot
ggplot(data = deg_qx_vs_qxap, aes(x = avg_log2FC, y = -log10(p_val_adj), col = diffexpressed)) +
  geom_point(alpha = 0.4, size = 1.5) + 
  theme_minimal() +
  scale_color_manual(values = c("blue", "grey", "red")) + # Blue=Down, Grey=No, Red=Up
  geom_vline(xintercept = c(-0.25, 0.25), col = "black", linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
  labs(title = "Volcano Plot: Qx.pa vs Qx.a",
       x = "Average log2 Fold Change",
       y = "-log10 Adjusted P-value") +
  # Optional: Label the top 10 most significant genes
  geom_text_repel(data = head(deg_qx_vs_qxap[deg_qx_vs_qxap$diffexpressed != "No", ], 10), 
                  aes(label = Gene), color = "black")
