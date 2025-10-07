# Loop through each unique gene in top_clusts_marks
ages <- c("E14.5", "P4/P5", "P30/P100", "P30/P100", "P30/P100", "18 Months", "Control WB", "Control WB", "LPC WM")
top_clusts <- c(18, 3, 1, 2, 4, 12, 5, 9, 6)
top_clusts_marks <- top_markers[top_clusts, ]

# Create plots
plots <- lapply(seq_along(top_clusts), function(i) {
  gene <- top_clusts_marks$gene[i]
  clust <- top_clusts_marks$cluster[i]
  age_group <- ages[i]
  log2FC <- round(top_clusts_marks$avg_log2FC[i], 2)
  
  # Create the FeaturePlot with no axes and no legend
  FeaturePlot(
    mglial_seurat, 
    features = gene,
    cols = c("gray", "blue"), 
    reduction = "umap",
    alpha = 0.4
  ) +
    ggtitle(
      gene, 
      subtitle = paste(
        paste("Cluster", clust, "Log2FC:", log2FC), 
        paste("DE Group:", age_group), 
        sep = "\n"
      )
    ) +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10, margin = margin(b = 10)),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "none" # Remove legends for individual plots
    )
})

# Arrange plots in a grid
library(patchwork)
combined_plot <- wrap_plots(plots, ncol = 3) # Adjust ncol for layout
combined_plot
