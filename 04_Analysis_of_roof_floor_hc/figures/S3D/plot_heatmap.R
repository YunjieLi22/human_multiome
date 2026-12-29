source("figures/markers.R")
d <- marker_data("S3D")
top <- HeatmapAnnotation(Type = display(types),
                         col = list(Type = setNames(cols_reh, display(types))),
                         show_annotation_name = FALSE)
hp <- Heatmap(d$z, name = "Expression", top_annotation = top,
              col = colorRamp2(c(-2, 0, 2), c("#4575B4", "white", "#D73027")),
              cluster_columns = FALSE, cluster_rows = FALSE,
              show_column_names = FALSE, show_row_names = FALSE)
pdf("results/S3D.pdf", width = 6, height = 9)
draw(hp)
dev.off()
