library(Seurat)

print("Loading Rdata file...")
object_name <- load("~/cell_migration/data/Control_case/GSM2599701_Gene.count.matrix.celegans.cell.Rdata")

# Let's see what the authors named the matrix inside the file
print(paste("The matrix inside the file is named:", object_name))

# 3. Extract the matrix into a standard variable using get()
counts_matrix <- get(object_name[1])

# 4. Create the Seurat Object directly from this matrix
celegans_seurat <- CreateSeuratObject(counts = counts_matrix, 
                                      project = "GSE98561_CE_1", 
                                      min.cells = 3, 
                                      min.features = 200)

print("Seurat object successfully created!")
celegans_seurat

# 5. Proceed with normal QC and filtering
celegans_seurat <- subset(celegans_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 3500)

# 6. Normalize, Find Variables, and Scale
celegans_seurat <- NormalizeData(celegans_seurat)
celegans_seurat <- FindVariableFeatures(celegans_seurat, selection.method = "vst", nfeatures = 2000)
celegans_seurat <- ScaleData(celegans_seurat)

# 7. PCA and UMAP
celegans_seurat <- RunPCA(celegans_seurat)
celegans_seurat <- FindNeighbors(celegans_seurat, dims = 1:20)
celegans_seurat <- FindClusters(celegans_seurat, resolution = 0.5)
celegans_seurat <- RunUMAP(celegans_seurat, dims = 1:20)

# Visualize
DimPlot(celegans_seurat, reduction = "umap", label = TRUE)
################################# hypodermal markers ###################################
#Sqt-1	WBGene00005016
#Dpy-5	WBGene00001067
#Col-12	WBGene00000601
#Mup-4	WBGene00003497

FeaturePlot(celegans_seurat, 
            features = c("WBGene00005016", "WBGene00001067"),
            order = TRUE, 
            min.cutoff = "q10", 
            cols = c("lightgrey", "red"))
FeaturePlot(celegans_seurat, 
            features = c("WBGene00000601", "WBGene00003497"),
            order = TRUE, 
            min.cutoff = "q10", 
            cols = c("lightgrey", "red"))
############################################# muscle markers #########################
#mup-2	WBGene00003495
#myo-3	WBGene00003515
FeaturePlot(celegans_seurat, 
            features = c("WBGene00003495","WBGene00003515"),
            order = TRUE, 
            min.cutoff = "q10", 
            cols = c("lightgrey", "red"))


############################################# ceolomocytes markers #########################
# cup-4 WBGene00000845
# lgc-26 WBGene00021981

FeaturePlot(celegans_seurat, 
            features = c("WBGene00000845","WBGene00021981"),
            order = TRUE, 
            min.cutoff = "q10", 
            cols = c("lightgrey", "red"))
#####################################################################################
celegans_seurat <- RenameIdents(celegans_seurat,
                                `14` = "coelomocytes",
                                #`0` = "Muscle", 
                                #`1` = "Muscle", 
                                #`4` = "Muscle",
                                #`23` = "Muscle",
                                #`6` = "Muscle",
                                #`17` = "Muscle",
                                #`18` = "Muscle",
                                `16` = "Hypodermis",
                                `7` = "Hypodermis",
                                `9` = "Hypodermis",
                                `10` = "Hypodermis")
celegans_seurat$CellType <- Idents(celegans_seurat)

# Plot the UMAP to verify the clusters have merged and are labeled correctly
DimPlot(celegans_seurat, reduction = "umap", label = TRUE, pt.size = 0.5)

deg_results <- FindMarkers(celegans_seurat, 
                           ident.1 = "Hypodermis", 
                           ident.2 = "coelomocytes",
                           min.pct = 0.25,      # Only test genes expressed in at least 25% of cells in either group (saves time)
                           logfc.threshold = 0.25) # Only test genes with at least a 0.25 log fold change

# View the top significant genes
head(deg_results)

deg_results$Gene <- rownames(deg_results)
deg_results <- deg_results[, c("Gene", "p_val", "avlg_log2FC", "pct.1", "pct.2", "p_val_adj")]

#write.csv(deg_results, file = "Controlcase_coelomocytes_vs_Muscle_DEGs_lfc025.csv", row.names = FALSE)

#################################################################################################
deg_results$diffexpressed <- "No"
# If log2FC > 0.25 and p-value < 0.05, set as "Up"
deg_results$diffexpressed[deg_results$avg_log2FC > 0.58 & deg_results$p_val_adj < 0.05] <- "Up"
# If log2FC < -0.25 and p-value < 0.05, set as "Down"
deg_results$diffexpressed[deg_results$avg_log2FC < -0.58 & deg_results$p_val_adj < 0.05] <- "Down"

# 2. Plot
ggplot(data = deg_results, aes(x = avg_log2FC, y = -log10(p_val_adj), col = diffexpressed)) +
  geom_point(alpha = 0.4, size = 1.5) + 
  theme_minimal() +
  scale_color_manual(values = c("blue", "grey", "red")) + # Blue=Down, Grey=No, Red=Up
  geom_vline(xintercept = c(-0.25, 0.25), col = "black", linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
  labs(title = "Volcano Plot: Qx vs Qx.ap",
       x = "Average log2 Fold Change",
       y = "-log10 Adjusted P-value") +
  # Optional: Label the top 10 most significant genes
  geom_text_repel(data = head(deg_results[deg_results$diffexpressed != "No", ], 10), 
                  aes(label = Gene), color = "black")
  
