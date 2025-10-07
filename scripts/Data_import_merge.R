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
