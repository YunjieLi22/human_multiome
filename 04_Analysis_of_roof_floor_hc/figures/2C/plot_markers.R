source("figures/markers.R")
d <- marker_data("2C")
z <- t(d$z)[rev(types), , drop = FALSE]
pct <- t(d$pct)[rev(types), , drop = FALSE]
col_fun <- colorRamp2(c(-2, 0, 2), c("#5DA4CE", "#F4F6C4", "#C20024"))
radius <- function(p) ifelse(is.na(p) | p == 0, 0, 1.2 + (p - 25) / 75 * 1.2)
dots <- function(j, i, x, y, width, height, fill) {
  grid.rect(x, y, width, height, gp = gpar(fill = "white", col = "grey85"))
  grid.circle(x, y, r = unit(radius(pct[cbind(i, j)]), "mm"),
              gp = gpar(fill = fill, col = "black", lwd = 0.6))
}
side <- rowAnnotation(Type = rev(types), col = list(Type = cols_reh),
                      show_legend = FALSE, show_annotation_name = FALSE)
key <- Legend(title = "Fraction expressed", labels = c(0, .25, .5, .75, 1),
              type = "points", pch = 16, size = unit(2 * radius(seq(0, 100, 25)), "mm"))
hp <- Heatmap(z, name = "Expression", col = col_fun, rect_gp = gpar(type = "none"),
              layer_fun = dots, row_labels = display(rownames(z)), row_names_side = "left",
              cluster_rows = FALSE, cluster_columns = FALSE, left_annotation = side,
              column_names_gp = gpar(fontsize = 8, fontface = "italic"))
pdf("results/2C.pdf", width = max(12, ncol(z) * 0.2 + 4), height = 6)
draw(hp, annotation_legend_list = list(key))
dev.off()
