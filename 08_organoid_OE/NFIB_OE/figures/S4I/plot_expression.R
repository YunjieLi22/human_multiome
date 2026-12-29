# Figure S4I | Three ordered blocks of genes in the mapped ISC/IDC and KOC cells.
plot_S4I <- function(result, file = "results/NFIB_OE/S4I_expression.pdf") {
  mat <- result$scaled
  block <- rep(seq_along(gene_blocks), lengths(gene_blocks))
  split <- block[match(rownames(mat), unlist(gene_blocks))]
  stopifnot(!anyNA(split))
  col_fun <- circlize::colorRamp2(c(-0.5, 0, 0.25, 0.5, 1),
                                 c("#2e7eb9", "#c3d8e9", "#fcfcfd", "#e9b1b6", "#c63440"))
  ht <- ComplexHeatmap::Heatmap(
    mat, name = "Average expression", col = col_fun,
    row_split = factor(split), row_gap = grid::unit(2, "mm"), row_title = NULL,
    cluster_rows = FALSE, cluster_row_slices = FALSE, cluster_columns = FALSE,
    column_title = "Organoid", column_names_side = "top", column_names_rot = 45,
    column_labels = c("Control", "NFIB OE"), width = grid::unit(13, "mm"),
    row_names_gp = grid::gpar(fontsize = 6, fontface = "italic"),
    column_names_gp = grid::gpar(fontsize = 8), border = "black",
    rect_gp = grid::gpar(col = "#a7acb2", lwd = 0.7),
    heatmap_legend_param = list(direction = "horizontal", at = c(-0.5, 0, 0.5, 1))
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  pdf(file, width = 2.8, height = 9)
  on.exit(dev.off())
  ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom")
}
