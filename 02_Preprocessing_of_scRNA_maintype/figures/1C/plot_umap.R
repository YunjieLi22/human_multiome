# Figure 1C | Pooled scRNA-seq embedding.
source("figures/common.R", local = TRUE)

plot_1C <- function(scRNA, type_col = "maintype", file = "results/1C_umap.pdf") {
  Idents(scRNA) <- main_types(scRNA[[]][[type_col]])
  p <- DimPlot(scRNA, cols = cols1, reduction = "harmony.umap", raster = FALSE) +
    tidydr::theme_dr(xlength = 0.2, ylength = 0.2,
                     arrow = grid::arrow(length = grid::unit(0.2, "inches"), type = "closed")) +
    theme(panel.grid = element_blank(), axis.title = element_text(face = 2, hjust = 0.03)) +
    ggtitle(sprintf("scRNA-seq (%s cells)", format(ncol(scRNA), big.mark = ",")))
  save_panel(p, file, 8, 6)
}
