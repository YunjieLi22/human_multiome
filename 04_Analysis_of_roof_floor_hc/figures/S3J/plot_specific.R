library(ComplexHeatmap)
library(circlize)
library(grid)
source("figures/style.R")

panels <- readRDS("results/S3J.rds")
names(cols_reh) <- display(names(cols_reh))
names(cols_age1) <- gsub("_", "-", names(cols_age1))
make_panel <- function(d, title, legend) {
  top <- HeatmapAnnotation(
    Age = d$groups$age, Type = display(d$groups$type),
    col = list(Age = cols_age1, Type = cols_reh),
    show_annotation_name = FALSE, show_legend = legend,
    annotation_legend_param = list(Age = list(title = "Gestational age",
      at = names(cols_age1), labels = age_label), Type = list(title = "Cell type",
      at = intersect(names(cols_reh), unique(display(panels[[1]]$groups$type)))))
  )
  side <- rowAnnotation(Type = display(d$gene_type), col = list(Type = cols_reh),
                        show_legend = FALSE, show_annotation_name = FALSE)
  Heatmap(d$z, name = "Expression", column_title = title,
          col = colorRamp2(c(-2, 0, 2), c("#4575B4", "#FFFFBF", "#D73027")),
          cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
          show_column_names = FALSE, top_annotation = top, left_annotation = side,
          show_heatmap_legend = legend, use_raster = FALSE)
}
# Separate viewports allow different gene counts in the two matrices.
pdf("results/S3J.pdf", width = 15, height = 8)
grid.newpage()
for (i in 1:2) {
  pushViewport(viewport(x = c(0.216, 0.716)[i], width = c(0.432, 0.568)[i]))
  title <- paste("Cell type-specific", c("upregulated", "downregulated")[i], "genes")
  draw(make_panel(panels[[i]], title, i == 2), newpage = FALSE)
  popViewport()
}
dev.off()
