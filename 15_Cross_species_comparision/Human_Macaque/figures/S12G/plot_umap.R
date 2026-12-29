library(Seurat)
library(ggplot2)

input <- readRDS("results/macaque.rds")
p <- DimPlot(input$atlas, reduction = "umap", group.by = "classification_big_final",
             label = TRUE, repel = TRUE) + NoLegend() + ggtitle("Adult macaque cochlea")
ggsave("results/S12G.pdf", p, width = 7, height = 6)
