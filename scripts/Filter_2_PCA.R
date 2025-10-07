# Import necessary libraries
library(R.utils)
library(Seurat)
library(data.table)
library(dplyr)

merged_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_allsamps")

head(Cells(merged_seurat))  # Display the first few cell names
length(unique(Cells(merged_seurat))) == length(Cells(merged_seurat))  # Check uniqueness
head(rownames(merged_seurat))


# Follow these steps according to Hammond Paper

# Filter out cells with fewer than 650 detected genes
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 650)

# Filter out genes expressed in fewer than 20 cells
merged_seurat <- subset(merged_seurat, subset = nCount_RNA > 20)


# RUN SEURAT WORKFLOW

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

## saveRDS(merged_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_allsamps_norm.RDS")
#merged_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_allsamps_norm.RDS")


all.genes <- rownames(merged_seurat)
merged_seurat <- ScaleData(merged_seurat, features = all.genes)

merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(object = merged_seurat))
print(merged_seurat[["pca"]], dims = 1:5, nfeatures = 5)

## saveRDS(merged_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Seurat_PCA.RDS")

VizDimLoadings(merged_seurat, dims = 1:2, reduction = "pca")
DimPlot(merged_seurat, reduction = "pca") + NoLegend()
DimHeatmap(merged_seurat, dims = 3, balanced = TRUE)

ElbowPlot(merged_seurat, ndims = 50, reduction = "pca")






# MY STUFF

# Scale the data and regress out mitochondrial percentage
merged_seurat <- ScaleData(merged_seurat, vars.to.regress = "percent.mt")


# Run PCA using the variable features
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(merged_seurat))

# Visualize the PCA results with an ElbowPlot to determine the number of PCs to use
