library(Seurat)
library(ggplot2)
library(patchwork)

input <- readRDS("results/macaque.rds")
types <- levels(factor(input$atlas$classification_big_final))
# Retain the notebook's within-age scaling and pooled five-year samples.
panels <- lapply(names(input$ages), function(age) {
  x <- subset(input$atlas, idents = input$ages[[age]])
  DotPlot(x, features = input$genes, group.by = "classification_big_final",
          scale = TRUE) +
    RotatedAxis() + scale_y_discrete(limits = types, drop = FALSE) +
    labs(title = age, x = "Gene symbol", y = "Cell type") +
    theme(axis.text = element_text(size = 15)) +
    scale_colour_gradient2(limits = c(-2.5, 2.5), low = "blue",
                           mid = "#FFFDD0", high = "#D30000",
                           name = "Average expression") +
    scale_size_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                          range = c(1, 25), name = "Percent expressed")
})
p <- wrap_plots(panels, nrow = 1, guides = "collect")
ggsave("results/S12H.pdf", p, width = 20, height = 8)
