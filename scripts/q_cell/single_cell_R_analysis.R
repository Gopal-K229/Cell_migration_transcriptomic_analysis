library(Seurat)
library(readxl)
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

##########################################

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


FeaturePlot(celegans_seurat, features = c("Score_Qx"), cols = c("lightgrey", "blue", "red"))
##########################################

deg_data <- read_excel("~/cell_migration/data/q_neuro/media-15.xlsx", sheet = "DEG_Q.a_vs_Q.p")
qa_genes <- list(deg_data$gene_id[deg_data$avg_log2FC > 1])
qp_genes <- list(deg_data$gene_id[deg_data$avg_log2FC < -1])

celegans_seurat <- AddModuleScore(celegans_seurat, features = qa_genes, name = "Anterior_Score")
celegans_seurat <- AddModuleScore(celegans_seurat, features = qp_genes, name = "Posterior_Score")

FeaturePlot(celegans_seurat, features = c("Anterior_Score1", "Posterior_Score1"))

#########################################


library(clusterProfiler)
library(org.Ce.eg.db)
qx_genes <- q_markers$gene_id[q_markers$cluster == "Qx.p"]
go_results <- enrichGO(gene         = qx_genes,
                       OrgDb         = org.Ce.eg.db,
                       keyType       = "SYMBOL", # Use "WORMBASE" if your IDs are WBGene...
                       ont           = "BP",     # Biological Process
                       pAdjustMethod = "BH",
                       qvalueCutoff  = 0.05)
dotplot(go_results, showCategory=15)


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

# 4. Visualize the "Running Sum" plot for a specific pathway like "Cell Migration"
gseaplot(gsea_results, geneSetID = 59, title = gsea_results$Description[59])

##########################################

celegans_markers <- FindAllMarkers(celegans_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
library(dplyr)
celegans_markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)





FeaturePlot(celegans_seurat, features = c("lad-2"))
FeaturePlot(celegans_seurat, features = c("mab-5"))
FeaturePlot(celegans_seurat, features = c("lin-39"))


top_subset <- c("mig-21", "cpn-1", "R05H11.2", "W07A12.4")
DotPlot(celegans_seurat, features = top_subset) + RotatedAxis()