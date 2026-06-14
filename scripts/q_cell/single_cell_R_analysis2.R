library(Seurat)

data_path <- "/home/csb/cell_migration/data/q_neuro/cell_ranger_output/outs/filtered_feature_bc_matrix.h5"

celegans_matrix <- Read10X_h5(data_path)
celegans_seurat <- CreateSeuratObject(
  counts = celegans_matrix, 
  project = "Celegans_scRNA", 
  min.cells = 3,      
  min.features = 200
)
celegans_seurat

celegans_mt_genes <- c("nduo-1", "nduo-2", "nduo-3", "nduo-4", "nduo-5", "nduo-6", "ctc-1", "ctc-2", "ctc-3", "ctb-1", "ndfl-4", "atp-6")
mt_features <- intersect(celegans_mt_genes, rownames(celegans_seurat))
celegans_seurat[["percent.mt"]] <- PercentageFeatureSet(celegans_seurat, features = mt_features)
VlnPlot(celegans_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

celegans_seurat <- subset(celegans_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 2000 & percent.mt < 5)

celegans_seurat <- NormalizeData(celegans_seurat)
celegans_seurat <- FindVariableFeatures(celegans_seurat, selection.method = "vst", nfeatures = 2000)
celegans_seurat <- ScaleData(celegans_seurat)
celegans_seurat <- RunPCA(celegans_seurat)
ElbowPlot(celegans_seurat)

celegans_seurat <- FindNeighbors(celegans_seurat, dims = 1:15)
celegans_seurat <- FindClusters(celegans_seurat, resolution = 0.5)

celegans_seurat <- RunUMAP(celegans_seurat, dims = 1:15)
DimPlot(celegans_seurat, reduction = "umap", label = TRUE)

celegans_markers <- FindAllMarkers(celegans_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
library(dplyr)
celegans_markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)