# Import necessary libraries
library(R.utils)
library(Seurat)
library(data.table)
library(dplyr)

# Establish location of raw DGE.gz files
directory <- "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/GSE121654_RAW"
gz_files <- list.files(directory, pattern = "\\.gz$", full.names = TRUE)

# Initialize an empty list to store Seurat objects
seurat_list <- list()

# Loop over the files
for (file_path in gz_files) {
  file_name <- basename(file_path)
  var_name <- gsub("\\.dge\\.txt\\.gz$", "", substr(file_name, 12, nchar(file_name)))
  
  # Read the file using fread and zcat
  file_content <- fread(cmd = paste("zcat", file_path))
  
  # Convert the data.table to a matrix
  counts_matrix <- as.matrix(file_content)
  
  # Set the rownames from the first column and remove it
  rownames(counts_matrix) <- counts_matrix[, 1]
  counts_matrix <- counts_matrix[, -1]
  
  # Create a Seurat object
  seurat_object <- CreateSeuratObject(
    counts = counts_matrix,
    project = var_name
  )
  
  # Store the Seurat object in the list
  seurat_list[[var_name]] <- seurat_object
}

# Merge all Seurat objects in the list
merged_seurat <- Reduce(function(x, y) merge(x, y), seurat_list)

head(Cells(merged_seurat))  # Display the first few cell names
length(unique(Cells(merged_seurat))) == length(Cells(merged_seurat))  # Check uniqueness
head(rownames(merged_seurat))

# Follow these steps according to Hammond Paper

# Filter out cells with fewer than 650 detected genes
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 650)

# Filter out genes expressed in fewer than 20 cells
merged_seurat <- subset(merged_seurat, subset = nCount_RNA > 20)
hamm_seurat <- merged_seurat

# RUN SEURAT WORKFLOW

hamm_seurat[["percent.mt"]] <- PercentageFeatureSet(hamm_seurat, pattern = "^MT-")
VlnPlot(hamm_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)


plot <- FeatureScatter(hamm_seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot

hamm_seurat <- NormalizeData(hamm_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
hamm_seurat <- FindVariableFeatures(hamm_seurat, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(hamm_seurat), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(hamm_seurat)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2

all.genes <- rownames(hamm_seurat)
hamm_seurat <- ScaleData(hamm_seurat, features = all.genes)

hamm_seurat <- RunPCA(hamm_seurat, features = VariableFeatures(object = hamm_seurat))


# MY STUFF


# Run ICA as in the Hammond paper
hamm_seurat <- RunICA(hamm_seurat, nics = 50)

# Normalize the data with log normalization
norm_seurat <- NormalizeData(merged_seurat, normalization.method = "LogNormalize", scale.factor = 10000)head

# Identify the 2000 most variable genes
var_norm_seurat <- FindVariableFeatures(norm_seurat, selection.method = "vst", nfeatures = 2000)

# Scale the data and regress out mitochondrial percentage
merged_seurat <- ScaleData(merged_seurat, vars.to.regress = "percent.mt")


# Run PCA using the variable features
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(merged_seurat))

# Visualize the PCA results with an ElbowPlot to determine the number of PCs to use
ElbowPlot(merged_seurat)





