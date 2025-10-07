# Import necessary libraries
library(R.utils)
library(Seurat)
library(data.table)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(pheatmap)

# Last saved just after turning in Project Part 2
## saveRDS(mglial_seurat, "~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Mglial_UMAP_ages.RDS")
mglial_seurat <- readRDS("~/ondemand/data/sys/dashboard/batch_connect/sys/hammond_data/Mglial_UMAP.RDS")

ElbowPlot(mglial_seurat, ndims = 50)

DimPlot(mglial_seurat, reduction = "umap", label = TRUE, repel = TRUE, alpha = 0.3)

# Find all markers
mglial.markers <- FindAllMarkers(mglial_seurat, only.pos = TRUE)

# Find top DE Markers
top.markers <- mglial.markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > 1, pct.1 > 0.25) %>%
  ungroup()

# Count the number of clusters each gene is associated with
gene_cluster_counts <- top.markers %>%
  group_by(gene) %>%
  summarise(cluster_count = n(), .groups = "drop")

# Filter top.markers to include only genes associated with one cluster
top.ind.markers <- top.markers %>%
  inner_join(gene_cluster_counts %>% filter(cluster_count == 1), by = "gene")

# Select the gene with the highest pct.1 for each cluster
max.ind.markers <- top.ind.markers %>%
  group_by(cluster) %>%
  slice_max(pct.1, n = 1) %>%
  ungroup()

# Define variable with highest DE genes per cluster
maxde.genes.bycluster <- unique(max.ind.markers$gene[1:19])



FeaturePlot(mglial_seurat, features = c("Cmtm6", "Rp2", "Xist"))



# Canonical microglia cell markers = c("Fcrls", "P2ry12", "Cx3cr1", "Trem2", "C1qa")

unif_markers <- FindAllMarkers(mglial_seurat, features = c("C1qa", "Fcrls", "Trem2"))
unif_markers

non_unif_markers <- FindAllMarkers(mglial_seurat, features = c("P2ry12", "Cx3cr1"))
non_unif_markers

FeaturePlot(mglial_seurat, features = c("C1qa", "Fcrls", "Trem2", "P2ry12", "Cx3cr1"))

# Segment Individual Seurat Objects by sample ages
sample_names <- unique(mglial_seurat$orig.ident)
E14_sample_names <- grep('E14', sample_names, value = TRUE)
P4.5_sample_names <- c(grep('P4', sample_names, value = TRUE), grep('P5', sample_names, value = TRUE))
P30_sample_names <- grep('P30', sample_names, value = TRUE)
P100_sample_names <- grep('P100', sample_names, value = TRUE)
Control_WB_sample_names <- P100_sample_names[9:11]
Saline_WM_sample_names <- P100_sample_names[12:14]
LPC_WM_sample_names <- P100_sample_names[15:17]
P100_sample_names <- P100_sample_names[1:8]
Old_sample_names <- grep('Old', sample_names, value = TRUE)

# Create different seurat objects by age group
E14_seurat <- subset(mglial_seurat, subset = orig.ident %in% E14_sample_names)
P4.5_seurat <- subset(mglial_seurat, subset = orig.ident %in% P4.5_sample_names)
P30_seurat <- subset(mglial_seurat, subset = orig.ident %in% P30_sample_names)
P100_seurat <- subset(mglial_seurat, subset = orig.ident %in% P100_sample_names)
Control_WB_seurat <- subset(mglial_seurat, subset = orig.ident %in% Control_WB_sample_names)
Saline_WM_seurat <- subset(mglial_seurat, subset = orig.ident %in% Saline_WM_sample_names)
LPC_WM_seurat <- subset(mglial_seurat, subset = orig.ident %in% LPC_WM_sample_names)
Old_seurat <- subset(mglial_seurat, subset = orig.ident %in% Old_sample_names)


# Create a new metadata column 'age_group'
mglial_seurat$age_group <- "Unknown"  # Default value

# Assign age groups based on 'orig.ident'
mglial_seurat$age_group[mglial_seurat$orig.ident %in% E14_sample_names] <- "E14"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% P4.5_sample_names] <- "P4/P5"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% P30_sample_names] <- "P30"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% P100_sample_names] <- "P100"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% Control_WB_sample_names] <- "Control WB"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% Saline_WM_sample_names] <- "Saline WM"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% LPC_WM_sample_names] <- "LPC WM"
mglial_seurat$age_group[mglial_seurat$orig.ident %in% Old_sample_names] <- "18 Months"

# Reorder the factor levels for the 'age_group' column
mglial_seurat$age_group <- factor(mglial_seurat$age_group, 
                                  levels = c("E14", "P4/P5", "P30", "P100", "18 Months", "Control WB", "Saline WM", "LPC WM"))

# Create R Color Brewer Palette
num_groups <- length(unique(mglial_seurat$age_group))
palette <- brewer.pal(n = max(3, min(num_groups, 12)), name = "Set1")

# Plot the cells according to Age Groups
DimPlot(mglial_seurat, reduction = "umap", group.by = "age_group", repel = TRUE, alpha = 0.2) +
  scale_color_manual(values = palette) + labs(title = "")


## Now we will assign sample group labels to each cluster

# Create a contingency table of clusters by age group
cluster_age_table <- table(mglial_seurat$seurat_clusters, mglial_seurat$age_group)

# Normalize by cluster to get proportions
cluster_age_proportions <- prop.table(cluster_age_table, margin = 1)
round(cluster_age_proportions, 2)
cluster_age_df <- as.data.frame(cluster_age_table)
colnames(cluster_age_df) <- c("Cluster", "AgeGroup", "CellCount")

# Bar plot of clusters grouped by age
ggplot(cluster_age_df, aes(x = Cluster, y = CellCount, fill = AgeGroup)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_color_manual(values = palette)
  labs(y = "Proportion of Cells", title = "Cluster Distribution by Age Group")
  
  
# Heat map of clusters grouped by age
pheatmap(
  mat = cluster_age_proportions,
  color = colorRampPalette(c("white", "gray"))(100), # Grayscale palette
  cluster_rows = TRUE,       # Cluster the rows (clusters)
  cluster_cols = FALSE,
  display_numbers = TRUE, 
  main = "Cluster Distribution by Age Group"
)


cluster_dominance <- apply(cluster_age_proportions, 1, function(x) {
  if (max(x) > 0.5) names(x)[which.max(x)] else "Mixed"
})


cluster_markers <- FindAllMarkers(mglial_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(cluster_markers)
# Input cluster specific markers from Hammond as 'marks'
marks <- c('Arg1','Rrm2','Ubec2c','Cenpa','Fabp5','Spp1','Hmox1','Ms4a7','Ccl4','Ifi27l2a')

cluster_markers[cluster_markers$gene == 'Arg1', ]

top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 1, with_ties = FALSE)

# View the result
overlap <- intersect(top_markers$gene, marks)
overlap
top_markers

hamm_overlap <- cluster_markers[cluster_markers$gene %in% marks, ]
unique(hamm_overlap$gene)

hamm_overlap_pretty <- hamm_overlap %>%
  mutate(across(where(is.numeric), ~ round(., 2)))

# Print the prettified table
print(hamm_overlap_pretty)
