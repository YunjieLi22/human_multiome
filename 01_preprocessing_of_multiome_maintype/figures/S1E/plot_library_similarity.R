# Figure S1E | snMultiome-seq only. Use the existing WNN coordinates.
library(ggplot2)
library(ComplexHeatmap)
library(grid)

s1e_colors <- c(
  "#159E91", "#39B8A5", "#318FC1", "#65B9D0", "#79B83A",
  "#657ED4", "#9274D8", "#AC70C9", "#CE78B5", "#7863AD",
  "#F08A38", "#F4A65A", "#D9B52B", "#E66B59", "#E982A5",
  "#D96B35", "#f0b3b4", "#EF987F", "#f1c815"
)

s1e_bubbles <- function(x, labels, radius = 4.5) {
  mat <- abs(x$r)
  text_mat <- x$labels
  at <- c(0, 0.25, 0.5, 0.75, 1)
  palette <- circlize::colorRamp2(at, c("#FFF7BC", "#FDCC8A", "#FC8D59", "#EF3B2C", "#D73027"))
  Heatmap(mat, name = "Correlation", col = palette,
          width = unit(10 * ncol(mat), "mm"), height = unit(10 * nrow(mat), "mm"),
          row_labels = labels, column_labels = labels, column_names_rot = 45,
          row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
          cluster_rows = FALSE, cluster_columns = FALSE, rect_gp = gpar(type = "none"),
          heatmap_legend_param = list(at = at, legend_height = unit(32, "mm"),
                                      title_position = "leftcenter-rot"),
          cell_fun = function(j, i, x, y, w, h, fill) {
            v <- mat[i, j]
            if (is.finite(v) && v > 0) {
              grid.circle(x, y, r = unit(v * radius, "mm"), gp = gpar(fill = fill, col = "black"))
            }
            grid.text(text_mat[i, j], x, y, gp = gpar(fontsize = 7, col = "white", lineheight = 0.85))
          })
}

plot_S1E <- function(results = readRDS("results/S1E/library_similarity.rds"),
                     labels = NULL, file = "results/S1E/S1E_snMultiome.pdf") {
  titles <- c(pcw11 = "10-11 PCW", pcw14 = "14 PCW", pcw16 = "16-17 PCW")
  results <- results[names(titles)]
  ids <- unlist(lapply(results, function(x) colnames(x$r)), use.names = FALSE)
  stopifnot(length(ids) == length(s1e_colors), !anyDuplicated(ids))
  if (is.null(labels)) labels <- setNames(ids, ids)
  if (anyDuplicated(names(labels)) || anyNA(labels[ids])) stop("Name each label by its library ID.")
  colors <- setNames(s1e_colors, ids)
  cells <- do.call(rbind, lapply(results, function(x) x$cells))
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  pdf(file, width = 25, height = 5.6, useDingbats = FALSE)
  on.exit(dev.off())
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 7, widths = unit(c(0.35, 3.3, 4.1, 3.3, 4.1, 3.3, 5.8), "null"))))
  grid.text("snMultiome-seq", rot = 90, vp = viewport(layout.pos.col = 1))
  for (i in seq_along(titles)) {
    block <- results[[i]]
    p <- ggplot(block$cells, aes(x, y, color = library)) +
      geom_point(size = 0.18, stroke = 0) +
      scale_color_manual(values = colors) +
      coord_equal(xlim = range(cells$x), ylim = range(cells$y)) +
      labs(title = titles[[i]]) + theme_void() +
      theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
    print(p, vp = viewport(layout.pos.col = 2 * i))
    pushViewport(viewport(layout.pos.col = 2 * i + 1))
    ht <- s1e_bubbles(block, unname(labels[colnames(block$r)]))
    draw(ht, newpage = FALSE, heatmap_legend_side = "left")
    popViewport()
  }
  popViewport()
  invisible(file)
}
