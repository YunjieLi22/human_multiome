library(Seurat)
library(ggplot2)
library(patchwork)
source("analysis/00_cell_types.R")

input <- readRDS("results/7I_markers.rds")
# Keep the same features and species order across each pair of heatmaps.
available <- Reduce(intersect, lapply(input$objects, function(x) {
  rownames(GetAssayData(x, assay = "RNA", layer = "scale.data"))
}))
panels <- list()
for (block in names(input$genes)) {
  features <- intersect(input$genes[[block]], available)
  if (!length(features)) stop("No shared scaled features for ", block)
  for (sp in names(input$objects)) {
    p <- DoHeatmap(input$objects[[sp]], assay = "RNA", slot = "scale.data",
                   features = features, group.colors = celltype_color) +
      scale_fill_gradientn(colors = c("#7dbad7", "white", "#e44530")) +
      theme(axis.text.y = element_blank()) + NoLegend() +
      ggtitle(paste(sp, gsub("_", " ", block), sep = " | "))
    panels[[length(panels) + 1]] <- p
  }
}
p <- wrap_plots(panels, ncol = 2, heights = lengths(input$genes))
ggsave("results/7I.pdf", p, width = 16, height = 14)
