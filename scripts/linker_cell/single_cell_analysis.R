library(Seurat)
library(readxl)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(harmony)

seurat_obj <- readRDS("~/cell_migration/data/linker_singleCell/cluster15_clean.Rds")
# 1. Join the split layers (CRITICAL for Seurat v5 subsets)
seurat_obj <- JoinLayers(seurat_obj)

# 2. Recalculate variance and PCA on the joined data
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 3. Run Harmony 
# We increase theta to 3 to force stronger mixing of the different worm strains
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "orig.ident", theta = 3)

# 4. Run UMAP on the Harmony embeddings
# We use 10 dimensions and give it a unique name so it doesn't overwrite the unintegrated UMAP
seurat_obj <- RunUMAP(seurat_obj, 
                      reduction = "harmony", 
                      dims = 1:10, 
                      reduction.name = "umap_harmony")

# 5. Plot the results
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "orig.ident") + 
  ggtitle("Subset UMAP - After Harmony Integration")

# 6. Check the markers
FeaturePlot(seurat_obj, features = c("flh-2"), reduction = "umap_harmony")





######################################################################################

library(Seurat)
library(readxl)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(harmony)

seurat_obj <- readRDS("~/cell_migration/data/linker_singleCell/cluster15_clean.Rds")

seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)

DimPlot(seurat_obj, reduction = "umap", group.by = "orig.ident") + ggtitle("Linker Cell Subset UMAP")
FeaturePlot(seurat_obj, features = c("myrf-1", "Y62F5A.9"), reduction = "umap")

seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "orig.ident")
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:4)
DimPlot(seurat_obj, reduction = "umap", group.by = "orig.ident") + 
  ggtitle("Subset UMAP - After Harmony Integration")
FeaturePlot(seurat_obj, features = c("flh-2"), reduction = "umap")






DimPlot(seurat_obj, reduction = "umap_harmony")

Idents(seurat_obj) <- "RNA_snn_res.0.5"
DimPlot(seurat_obj, reduction = "umap_harmony", label = TRUE)


DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "orig.ident") + ggtitle("Harmony Integrated UMAP by Sample")
DimPlot(seurat_obj, reduction = "umap_harmony", split.by = "orig.ident", ncol = 3)

DimPlot(seurat_obj, 
        reduction = "umap_harmony", 
        group.by = "seurat_clusters", # or whichever resolution you chose, e.g., RNA_snn_res.0.5
        label = TRUE, 
        label.size = 4) + 
  NoLegend()


DimPlot(seurat_obj, reduction = "umap_harmony")
seurat_obj <- JoinLayers(seurat_obj)

seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:10) 
seurat_obj <- FindClusters(seurat_obj, resolution = 0.1)
DimPlot(seurat_obj, reduction = "umap")
FeaturePlot(seurat_obj, features = c("flh-2", "him-4"), reduction = "umap_harmony")


seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:15)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.4)

p1 <- DimPlot(seurat_obj, reduction = "umap_harmony", label = TRUE, repel = TRUE) + 
  ggtitle("Unsupervised Clusters")

# Plot 2: Visualizing by your specific conditions 
# (Assuming the "OS..." condition names are stored in the 'orig.ident' metadata column)
p2 <- DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "orig.ident") + 
  ggtitle("By Experimental State")

# Display side-by-side
p1 | p2