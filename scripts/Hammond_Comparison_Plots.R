# Loop through each unique gene in hamm_overlap
plots <- lapply(c(1, 2, 3, 5, 6, 7, 8, 15), function(i) {
  gene <- hamm_overlap$gene[i]
  clust <- hamm_overlap$cluster[i]
  log2FC <- round(hamm_overlap$avg_log2FC[i], 2)
  
  # Create the FeaturePlot with no axes and no legend
  FeaturePlot(
    mglial_seurat, 
    features = gene,
    cols = c("gray", "blue"), 
    reduction = "umap",
    alpha = 0.4
  ) +
    ggtitle(gene, subtitle = paste("Cluster", clust, "Log2FC:", log2FC)) +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10, face = "italic")
    )
})

# Arrange plots in a grid
combined_plot <- wrap_plots(plots, ncol = 3) # Adjust ncol for layout
combined_plot