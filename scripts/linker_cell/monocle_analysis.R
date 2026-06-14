library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(ggrepel)
library(clusterProfiler)
library(org.Ce.eg.db)
library(dplyr)
library(enrichplot)
### we are currently using the precalculated umap from the preprint data shared with Prof. Priti
# Load your linker cell Seurat object
linker_seurat <- readRDS("~/cell_migration/data/linker_singleCell/cluster15_clean.Rds")
cds <- as.cell_data_set(linker_seurat)
rowData(cds)$gene_short_name <- rownames(cds)

cds <- estimate_size_factors(cds)
cds <- cluster_cells(cds, resolution=1e-3)

cds <- learn_graph(cds)

plot_cells(cds, 
           cell_size = 1.5,
           color_cells_by = "cluster", 
           label_groups_by_cluster = FALSE,
           label_leaves = FALSE, 
           label_branch_points = FALSE)

cds <- order_cells(cds)
plot_cells(cds,
           color_cells_by = "pseudotime",
           cell_size = 1.5,
           label_cell_groups = FALSE,
           label_leaves = FALSE,
           label_branch_points = FALSE,
           graph_label_size = 5) +
  ggtitle("C. elegans Linker Cell Trajectory (Migration to Death)") +
  theme(plot.title = element_text(hjust = 5))

plot_cells(cds, 
           genes = "him-4",
           cell_size = 1.5,
           label_cell_groups = FALSE,
           show_trajectory_graph = TRUE)

######################################### manual clustering #########################################################
colData(cds)$manual_cluster <- "Unassigned"

migrating_subset <- choose_cells(cds)
colData(cds)[rownames(colData(migrating_subset)), "manual_cluster"] <- "Migrating"

dying_subset <- choose_cells(cds)
colData(cds)[rownames(colData(dying_subset)), "manual_cluster"] <- "Dying"

plot_cells(cds, 
           color_cells_by = "manual_cluster",
           cell_size = 1.2)

cds_analyzed <- cds[, colData(cds)$manual_cluster %in% c("Migrating", "Dying")]

# Run the marker test to find genes specific to each state
marker_test_res <- top_markers(cds_analyzed, 
                               group_cells_by = "manual_cluster", 
                               reference_cells = NULL, 
                               cores = 4)

# Extract the top driving genes for the migrating cells
migrating_markers <- marker_test_res %>% 
  filter(cell_group == "Migrating" & marker_test_q_value < 0.05) %>% 
  arrange(desc(specificity))

# View the top results
head(migrating_markers)

################  heatmap ##################################################

# 1. Define your specific genes of interest
genes_to_plot <- c("hlh-3", "nhr-67", "lin-29", "dmd-3", "mab-3", "let-7", 
                   "rpn-5", "rpt-6", "pbs-5") 

# 2. Extract the subset of data for these genes from your Monocle CDS
cds_subset <- cds_analyzed[rowData(cds)$gene_short_name %in% genes_to_plot, ]

# Extract normalized expression matrix
expr_matrix <- normalized_counts(cds_subset)



colData(cds_subset)$pseudotime <- pseudotime(cds_subset)
cell_meta <- as.data.frame(colData(cds_subset))
cell_meta <- cell_meta[!is.infinite(cell_meta$pseudotime) & !is.na(cell_meta$pseudotime), ]
cell_meta <- cell_meta[order(cell_meta$pseudotime), ]


# 4. Reorder the expression matrix to match the sorted cells
expr_matrix <- expr_matrix[, rownames(cell_meta)]
# Ensure rownames are gene names, not Ensembl IDs
rownames(expr_matrix) <- rowData(cds_subset)$gene_short_name

# Scale the data (Z-score) across rows for better heatmap contrast
expr_scaled <- t(scale(t(as.matrix(expr_matrix))))

# 5. Create the top annotation bars (State and Pseudotime)
# Adjust "manual_cluster" below to whatever you named your migrating/dying column
ha <- HeatmapAnnotation(
  State = cell_meta$manual_cluster, 
  Pseudotime = cell_meta$pseudotime,
  col = list(
    State = c("Migrating" = "#56B4E9", "Dying" = "#F0E442"), # Blue and Yellow/Orange
    Pseudotime = colorRamp2(c(0, max(cell_meta$pseudotime)), c("#440154", "#FDE725")) # Viridis purple to yellow
  )
)

# 6. Draw the Heatmap
Heatmap(expr_scaled,
        top_annotation = ha,
        cluster_columns = FALSE, # CRITICAL: Keeps cells ordered by pseudotime
        cluster_rows = FALSE,    # Set to TRUE if you want genes to cluster automatically
        show_column_names = FALSE,
        name = "Z-score Expression",
        row_names_side = "right")


################  volcano plot ##################################################

gene_fits <- fit_models(cds_analyzed, model_formula_str = "~manual_cluster")
fit_coefs <- coefficient_table(gene_fits)

# 3. Filter for the specific comparison term
# Monocle appends the condition to the column name. 
# If your column is 'manual_cluster' and a state is 'Dying', the term is 'manual_clusterDying'
volcano_data <- fit_coefs %>%
  filter(term == "manual_clusterMigrating") %>%
  # Remove NAs to prevent plotting errors
  filter(!is.na(q_value) & !is.na(estimate))

# 4. Define significance thresholds
logFC_threshold <- 1.0  # Log fold-change cutoff
qval_threshold <- 0.05  # Significance cutoff

# Add a column determining if a gene is significantly upregulated, downregulated, or neither
volcano_data <- volcano_data %>%
  mutate(Significance = case_when(
    q_value < qval_threshold & estimate > logFC_threshold ~ "Up in Dying",
    q_value < qval_threshold & estimate < -logFC_threshold ~ "Up in Migrating",
    TRUE ~ "Not Significant"
  ))

# 5. Plot the Volcano
ggplot(volcano_data, aes(x = estimate, y = -log10(q_value), color = Significance)) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_color_manual(values = c("Up in Dying" = "#D55E00", 
                                "Up in Migrating" = "#0072B2", 
                                "Not Significant" = "grey80")) +
  theme_classic() +
  labs(x = "Log2 Fold Change (Dying vs Migrating)", 
       y = "-log10(Adjusted P-value)", 
       title = "Differential Expression: Dying vs Migrating Cells") +
  # Add threshold lines
  geom_vline(xintercept = c(-logFC_threshold, logFC_threshold), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(qval_threshold), linetype = "dashed", color = "black", alpha = 0.5) +
  # Optional: Label the top genes using ggrepel
  ggrepel::geom_text_repel(data = volcano_data %>% filter(q_value < 1e-10 & abs(estimate) > 2),
                           aes(label = gene_short_name), 
                           color = "black", 
                           size = 3,
                           max.overlaps = 15)

################## back to seurat   ##########################################################
library(Seurat)

# 1. Extract the raw count matrix and metadata from the Monocle object
raw_counts <- exprs(cds_analyzed)
cell_metadata <- as.data.frame(colData(cds_analyzed))

# 2. Initialize the Seurat object
seurat_obj <- CreateSeuratObject(counts = raw_counts, 
                                 meta.data = cell_metadata)

# 3. Transfer the Monocle UMAP coordinates to Seurat
# This ensures you don't have to recalculate the UMAP and your plot looks identical
seurat_obj[["umap"]] <- CreateDimReducObject(embeddings = reducedDims(cds_analyzed)$UMAP, 
                                             key = "UMAP_", 
                                             assay = DefaultAssay(seurat_obj))

# 4. Set the active identity to your manual annotations
Idents(seurat_obj) <- "manual_cluster"

# Verify the transfer worked
DimPlot(seurat_obj, reduction = "umap")

DimPlot(seurat_obj, 
        reduction = "umap", 
        group.by = "manual_cluster")
colnames(seurat_obj@meta.data)

Idents(seurat_obj) <- seurat_obj$manual_cluster

# Verify it worked (this should print your cluster names: "Migrating", "Dying", etc.)
levels(seurat_obj)

#############################   volcano   #####################################
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

# 2. Now run FindMarkers (Seurat will successfully find the 'data' layer)
deg_results <- FindMarkers(seurat_obj, 
                           ident.1 = "Dying", 
                           ident.2 = "Migrating",
                           test.use = "wilcox", 
                           min.pct = 0.1,       
                           logfc.threshold = 0.1) 

# 3. Add a column for gene symbols
deg_results$gene_symbol <- rownames(deg_results)

# 4. View the top upregulated genes in the Dying cluster
head(deg_results %>% arrange(desc(avg_log2FC)))



log2fc_cutoff <- 0.5  # Fold-change threshold
padj_cutoff <- 0.05   # Adjusted p-value threshold

# 2. Categorize genes into Up, Down, or Not Significant
plot_data <- deg_results %>%
  mutate(Significance = case_when(
    p_val_adj < padj_cutoff & avg_log2FC > log2fc_cutoff ~ "Up in Dying",
    p_val_adj < padj_cutoff & avg_log2FC < -log2fc_cutoff ~ "Up in Migrating",
    TRUE ~ "Not Significant"
  ))

# 3. Build the Volcano Plot
ggplot(plot_data, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
  geom_point(alpha = 0.8, size = 1.8) +
  
  # Custom color palette (Colorblind-friendly)
  scale_color_manual(values = c("Up in Dying" = "#D55E00",      # Vermillion/Orange
                                "Up in Migrating" = "#0072B2",  # Blue
                                "Not Significant" = "grey80")) +
  
  # Aesthetics and layout
  theme_classic(base_size = 14) +
  labs(x = "Log2 Fold Change (Dying vs Migrating)",
       y = "-log10(Adjusted P-value)",
       title = "Differential Expression Profile") +
  
  # Add horizontal and vertical significance cutoffs
  geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff), linetype = "dashed", color = "black", alpha = 0.4) +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "black", alpha = 0.4) +
  
  # Center the X-axis around 0
  xlim(c(-max(abs(plot_data$avg_log2FC)), max(abs(plot_data$avg_log2FC)))) +
  
  # 4. Label the top significant genes (e.g., top 10 most significant per state)
  geom_text_repel(
    data = plot_data %>% 
      filter(Significance != "Not Significant") %>% 
      slice_min(n = 15, order_by = p_val_adj),
    aes(label = gene_symbol),
    color = "black",
    size = 3.5,
    max.overlaps = 20,
    box.padding = 0.5,
    point.padding = 0.3
  )


#############################   heatmap   #####################################

# 1. Extract the Top 10 and Bottom 10 significant genes
# Top 10 upregulated in Dying (highest positive log2FC)
top10_dying <- deg_results %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 0) %>%
  slice_max(n = 10, order_by = avg_log2FC)

# Top 10 upregulated in Migrating (lowest negative log2FC)
top10_migrating <- deg_results %>%
  filter(p_val_adj < 0.05 & avg_log2FC < 0) %>%
  slice_min(n = 10, order_by = avg_log2FC)

# Combine the gene names into a single list
top20_genes <- c(top10_dying$gene_symbol, top10_migrating$gene_symbol)

# 2. Scale the data for just these specific genes
seurat_obj <- ScaleData(seurat_obj, features = top20_genes)

# 3. Plot the Heatmap
DoHeatmap(seurat_obj, 
          features = top20_genes, 
          group.by = "manual_cluster", # Group cells by your manual annotations
          size = 4,                    # Adjust size of gene names on the Y-axis
          angle = 0,                   # Keeps the top group labels horizontal
          hjust = 0.5) +               # Centers the top group labels
  
  # Custom color gradient to match your volcano plot (Blue to White to Orange/Vermillion)
  scale_fill_gradientn(colors = c("#0072B2", "white", "#D55E00"), 
                       name = "Z-score") +
  
  # Optional layout tweaking
  theme(axis.text.y = element_text(face = "italic")) # Italicize gene names


################################  GO enrichment ##################################
sig_dying_genes <- deg_results %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 0.5) %>%
  pull(gene_symbol)

# 2. Run the GO Enrichment
go_results <- enrichGO(gene          = sig_dying_genes,
                       OrgDb         = org.Ce.eg.db,
                       keyType       = "SYMBOL", 
                       ont           = "BP",      # BP = Biological Process
                       pAdjustMethod = "BH",
                       pvalueCutoff  = 0.05)

# 3. Visualize with a Dotplot
dotplot(go_results, showCategory = 15) + 
  ggtitle("GO Enrichment: Upregulated in Dying Cells")

sig_dying_genes <- deg_results %>%
  filter(p_val_adj < 0.05 & avg_log2FC < 0.5) %>%
  pull(gene_symbol)

# 2. Run the GO Enrichment
go_results <- enrichGO(gene          = sig_dying_genes,
                       OrgDb         = org.Ce.eg.db,
                       keyType       = "SYMBOL", 
                       ont           = "BP",      # BP = Biological Process
                       pAdjustMethod = "BH",
                       pvalueCutoff  = 0.05)

# 3. Visualize with a Dotplot
dotplot(go_results, showCategory = 15) + 
  ggtitle("GO Enrichment: Upregulated in Migrating Cells")




############################################################ GSEA #######################################


ranked_data <- deg_results %>%
  arrange(desc(avg_log2FC)) # Sort from highest to lowest

# Create the named vector
gene_list <- ranked_data$avg_log2FC
names(gene_list) <- ranked_data$gene_symbol

# 2. Run GSEA
gsea_results <- gseGO(geneList     = gene_list,
                      OrgDb        = org.Ce.eg.db,
                      keyType      = "SYMBOL",
                      ont          = "BP",
                      minGSSize    = 10,   # Ignore tiny pathways
                      maxGSSize    = 500,  # Ignore overly broad pathways
                      pvalueCutoff = 0.05,
                      verbose      = FALSE)

# 3. Visualize the overall GSEA results using a Ridgeplot
ridgeplot(gsea_results, showCategory = 15) + 
  ggtitle("GSEA: Dying vs Migrating Shifts")





















































############################   custom UMAP   ######################################


set.seed(1234)

# 2. Preprocess the data (Monocle's version of PCA)
# Using 30-50 dimensions is standard for C. elegans developmental datasets
cds <- preprocess_cds(cds, num_dim = 30)

# 3. Align the batches (assuming you created the 'strain' column)
colData(cds)$strain <- ifelse(grepl("OS514", colData(cds)$dataset), "OS514", "OS8909")
cds <- align_cds(cds, alignment_group = "dataset")

# 4. Calculate your native UMAP
# TWEAK THESE: 
# Increase n_neighbors (e.g., 30-50) to preserve the long, continuous global trajectory.
# Increase min_dist (e.g., 0.3 or 0.4) if the cells are too clumped together compared to the paper.
cds <- reduce_dimension(cds, 
                        preprocess_method = "Aligned", 
                        reduction_method = "UMAP",
                        umap.min_dist = 0.1,      # Default is 0.1
                        umap.n_neighbors = 15L)   # Default is 15

# 5. Cluster the cells
# If the line still bends weirdly after running this pipeline, try changing 
# the resolution (e.g., 1e-2 or 1e-4) to change where the cluster centers fall.
cds <- cluster_cells(cds, resolution = 1e-3)

# 6. Learn the trajectory graph
# use_partition = FALSE forces Monocle to draw a single continuous 
# trajectory rather than breaking it up based on hard cluster boundarie


#cds <- learn_graph(cds) 
cds <- learn_graph(cds, 
                   use_partition = FALSE, 
                   close_loop = FALSE)
# 7. Order cells (click the starting node at the bottom right)
cds <- order_cells(cds)

# 8. Plot the final result
plot_cells(cds,
           color_cells_by = "pseudotime",
           cell_size = 1.5,
           label_cell_groups = FALSE,
           label_leaves = FALSE,
           label_branch_points = FALSE,
           graph_label_size = 5) +
  ggtitle("Native Monocle UMAP: Linker Cell Trajectory") +
  theme(plot.title = element_text(hjust = 0.5))

plot_cells(cds, 
           genes = "flh-2",
           cell_size = 1.5,
           label_cell_groups = FALSE,
           show_trajectory_graph = TRUE)

plot_cells(cds,
           color_cells_by = "dataset",       # This colors the dots by your dataset entries
           label_cell_groups = FALSE,        # Hides the text labels over the clusters
           label_leaves = FALSE,
           label_branch_points = FALSE,
           cell_size = 1.5) +
  ggtitle("UMAP Colored by Original Dataset") +
  theme(plot.title = element_text(hjust = 0.5))


##################################################################################################


colData(cds)$strain <- ifelse(grepl("OS514", colData(cds)$dataset), "OS514", "OS8909")
table(colData(cds)$strain)

cds <- preprocess_cds(cds, num_dim = 50)
cds <- align_cds(cds, alignment_group = "strain")
cds <- reduce_dimension(cds, preprocess_method = "Aligned")

cds <- cluster_cells(cds)
cds <- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = "strain", 
           label_groups_by_cluster = FALSE, 
           label_leaves = FALSE, 
           label_branch_points = FALSE)






cds <- preprocess_cds(cds, num_dim = 100)
plot_pc_variance_explained(cds)
cds <- reduce_dimension(cds)
plot_cells(cds)




