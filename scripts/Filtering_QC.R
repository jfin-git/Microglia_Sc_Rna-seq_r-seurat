# Import necessary libraries
library(R.utils)
library(Seurat)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)


merged_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_allsamps")

head(Cells(merged_seurat))  # Display the first few cell names
length(unique(Cells(merged_seurat))) == length(Cells(merged_seurat))  # Check uniqueness
head(rownames(merged_seurat))


# Follow these steps according to Hammond Paper

# Filter out cells with fewer than 650 detected genes
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 650)

# Filter out genes expressed in fewer than 20 cells
merged_seurat <- subset(merged_seurat, subset = nCount_RNA > 20)


# ADAPTED SEURAT SCALING AND PCA WORKFLOW

# Check for mitochondria marker genes
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")
sum(merged_seurat$percent.mt)


# Subset some samples and Violin Plot
samp_names <- unique(merged_seurat@meta.data$orig.ident)
# Run below 3 lines of code for however many samples you want in plot
sample_no <- 20
sample_seurat <- subset(merged_seurat, subset = orig.ident == samp_names[sample_no])
sample_seurat_list[[samp_names[sample_no]]] <- sample_seurat
# Run below 2 lines of code to merge and plot 
merged_sample_seurat <- Reduce(function(x, y) merge(x, y), sample_seurat_list)
VlnPlot(merged_sample_seurat, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2)


plot <- FeatureScatter(merged_seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot

merged_seurat <- NormalizeData(merged_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
merged_seurat <- FindVariableFeatures(merged_seurat, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(merged_seurat), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(merged_seurat)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2

## saveRDS(merged_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_mousesamps_norm.RDS")
## merged_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_mousesamps_norm.RDS")

# Scale Data
all.genes <- rownames(merged_seurat)
merged_seurat <- ScaleData(merged_seurat, features = all.genes, verbose = TRUE)

# Run 1st round PCA
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(object = merged_seurat), verbose = TRUE)
print(merged_seurat[["pca"]], dims = 1:5, nfeatures = 5)


## saveRDS(merged_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_PCA.RDS") # Took a long time
merged_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_PCA.RDS") # Only about a minute

mouse_samps <- unique(merged_seurat$orig.ident)[1:41]
merged_seurat <- subset(merged_seurat, subset = orig.ident %in% mouse_samps)

# look at PCA plots and heat maps
VizDimLoadings(merged_seurat, dims = 1:2, reduction = "pca")
DimPlot(merged_seurat, reduction = "pca")
DimHeatmap(merged_seurat, dims = 1:9, cells = 500, balanced = TRUE)

# Highlight individual samples
merged_seurat$highlight <- ifelse(merged_seurat$orig.ident == "E14_F_B12", "E14_F_B12", "Other")
colors <- c("E14_F_B12" = "red", "Other" = "gray")
DimPlot(merged_seurat, dims = c(1,2), reduction = "pca", group.by = "highlight", cols = colors, pt.size = 0.5, label=TRUE)

# Highlight individual genes
FeaturePlot(merged_seurat,
            features = "Fcrls", 
            reduction = "pca", 
            pt.size = 0.5)

# Generate elbow plot to see how much of the sample variance is captured by each PC
ElbowPlot(merged_seurat, ndims = 50, reduction = "pca")
head(merged_seurat@reductions$pca@stdev^2, 21) 
Loadings(merged_seurat, reduction = "pca")

# Run clustering (Louvain clustering Algorithm) and join layers
merged_seurat <- FindNeighbors(merged_seurat, dims = 1:50)
merged_seurat <- FindClusters(merged_seurat, resolution = 0.8)
table(Idents(merged_seurat)) # View cluster sizes
merged_seurat <- JoinLayers(merged_seurat)


# View Neuron Cell markers
FeaturePlot(merged_seurat, features = c("Tubb3", "Meg3", "Dcx", "Cx3cr1"), dims = c(1,2))
VlnPlot(merged_seurat, features = c("Tubb3", "Meg3", "Dcx", "Cx3cr1"), group.by = "seurat_clusters")


# View AOE cell markers
FeaturePlot(merged_seurat, features = c("Gfap", "Olig1", "Vtn"), dims = c(1,2))
VlnPlot(merged_seurat, features = c("Pecam1", "Fn1", "Flt1", "Tek"))

# Create tables with DE marker genes for NAOE cells
markers <- FindAllMarkers(merged_seurat, features = top10)
neuron_makrkers <- FindAllMarkers(merged_seurat, features = c("Tubb3", "Meg3", "Dcx"))
aoe_markers <- FindAllMarkers(merged_seurat, features = c("Gfap", "Olig1", "Vtn"))
naoe_markers <- bind_rows(neuron_makrkers, aoe_markers)

# Filter for significant markers were NAOE cells are DE more than others
significant_markers <- naoe_markers %>%
  filter(p_val_adj < 0.05, pct.1 > pct.2) %>%
  arrange(cluster, desc(avg_log2FC))

# View clusters with significant marker expression
significant_markers
clusters_to_remove <- unique(significant_markers$cluster)
clusters_to_remove

# Subset Seurat object to exclude clusters to remove
clusters_to_keep <- setdiff(levels(merged_seurat), clusters_to_remove)
mglial_seurat <- subset(merged_seurat, idents = clusters_to_keep)

# Run 2nd round PCA
mglial_seurat <- RunPCA(mglial_seurat, features = VariableFeatures(object = mglial_seurat), verbose = TRUE)
print(mglial_seurat[["pca"]], dims = 1:5, nfeatures = 5)

VizDimLoadings(mglial_seurat, dims = 1:2, reduction = "pca")
DimPlot(mglial_seurat, reduction = "pca", group.by = "orig.ident")
DimHeatmap(mglial_seurat, dims = 1:9, cells = 500, balanced = TRUE)

# Generate elbow plot to see how much of the sample variance is captured by each PC
ElbowPlot(mglial_seurat, ndims = 50, reduction = "pca")
head(mglial_seurat@reductions$pca@stdev^2, 25) 
Loadings(mglial_seurat, reduction = "pca")

# Run clustering (Louvain clustering Algorithm) and join layers
mglial_seurat <- FindNeighbors(mglial_seurat, dims = 1:50)
mglial_seurat <- FindClusters(mglial_seurat, resolution = 0.8)
table(Idents(mglial_seurat)) # View cluster sizes
mglial_seurat <- JoinLayers(mglial_seurat)

# Run and plot UMAP
mglial_seurat <- RunUMAP(mglial_seurat, dims = 1:20)
DimPlot(mglial_seurat, reduction = "umap")

# Save progress
## saveRDS(mglial_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Mglial_UMAP.RDS")
