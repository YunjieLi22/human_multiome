library(pheatmap)
library(grid)
source("analysis/00_cell_types.R")

input <- readRDS("results/S12A_expression.rds")
# Transpose the notebook layout and scale each gene across cell types.
draw_species <- function(sp) {
  m <- input$means[[sp]]
  z <- t(scale(t(m)))
  z[!is.finite(z)] <- 0
  z[z > 3] <- 3
  z[z < -3] <- -3
  pheatmap(z, main = sp, cluster_rows = FALSE, cluster_cols = FALSE,
           labels_col = unname(type_labels), fontsize_row = 5, border_color = NA,
           annotation_col = data.frame(Type = colnames(m), row.names = colnames(m)),
           annotation_row = input$annotation,
           annotation_colors = list(Type = celltype_color,
                                    Category = c(nonsyndromic = "#984EA3", Syndrome = "#FF7F00")),
           color = colorRampPalette(c("#47004a", "#006f89", "#ffdc00"))(500),
           breaks = seq(-3, 3, length.out = 501), legend = sp == "Mouse",
           annotation_legend = sp == "Mouse", silent = TRUE)$gtable
}
pdf("results/S12A.pdf", width = 15, height = max(10, nrow(input$annotation) * 0.09))
grid.newpage()
for (i in 1:2) {
  pushViewport(viewport(x = c(0.21, 0.71)[i], width = c(0.42, 0.58)[i]))
  grid.draw(draw_species(names(input$means)[i]))
  popViewport()
}
dev.off()
