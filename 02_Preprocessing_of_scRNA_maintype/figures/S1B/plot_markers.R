# Figure S1B | Marker expression and the fraction of expressing cells.
source("figures/common.R", local = TRUE)
library(ComplexHeatmap)
library(grid)

marker_matrices <- function(df) {
  df <- df[complete.cases(df), ]
  if (!nrow(df)) stop("No complete marker values.")
  wide <- function(value) {
    tab <- tidyr::pivot_wider(df[, c("features.plot", "id", value)],
                              names_from = id, values_from = tidyselect::all_of(value))
    mat <- as.matrix(tab[, -1, drop = FALSE])
    rownames(mat) <- as.character(tab$features.plot)
    mat
  }
  expr <- wide("avg.exp.scaled")
  pct <- wide("pct.exp")
  genes <- rev(rownames(expr))
  list(expr = expr[genes, , drop = FALSE], pct = pct[genes, colnames(expr), drop = FALSE])
}

draw_markers <- function(mats, file) {
  exp_mat <- mats$expr
  percent_mat <- mats$pct
  col_fun <- circlize::colorRamp2(
    c(-2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2),
    c("#4575b4", "#74add1", "#abd9e9", "#e0f3f8", "#fee090", "#fdae61", "#f46d43", "#d73027")
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  pdf(file, width = 6.5, height = max(6, nrow(exp_mat) * 0.23 + 1.8))
  on.exit(dev.off())
  column_ha <- HeatmapAnnotation(cluster = colnames(exp_mat),
                                 col = list(cluster = cols1), na_col = "grey")
  layer_fun <- function(j, i, x, y, w, h, fill) {
    grid.rect(x, y, w, h, gp = gpar(col = "grey", fill = "white"))
    grid.circle(x, y, r = pindex(percent_mat, i, j) / 100 * unit(2.8, "mm"),
                gp = gpar(fill = col_fun(pindex(exp_mat, i, j)), col = "black"))
  }
  fractions <- c(0, 0.25, 0.5, 0.75, 1)
  keys <- lapply(fractions, function(f) {
    force(f)
    function(x, y, w, h) grid.circle(x, y, r = f * unit(2.8, "mm"), gp = gpar(fill = "black"))
  })
  size_legend <- Legend(labels = fractions, title = "pt", graphics = keys)
  hp <- Heatmap(
    exp_mat, name = "hp", heatmap_legend_param = list(title = "expression"),
    col = col_fun, rect_gp = gpar(type = "none"), layer_fun = layer_fun,
    row_names_gp = gpar(fontsize = 6.5), row_names_side = "left", row_title = NULL,
    cluster_columns = FALSE, cluster_rows = FALSE,
    column_names_rot = 45, column_names_gp = gpar(fontsize = 8),
    border = "black", bottom_annotation = column_ha, show_parent_dend_line = FALSE
  )
  draw(hp, annotation_legend_list = list(size_legend))
  invisible(mats)
}

plot_S1B <- function(scRNA, markers, type_col = "maintype", file = "results/S1B_markers.pdf") {
  Idents(scRNA) <- main_types(scRNA[[]][[type_col]])
  p <- DotPlot(scRNA, features = markers)
  draw_markers(marker_matrices(p$data), file)
}
