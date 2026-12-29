# Figure 1C | Main cell types on the pooled WNN embedding.
source("figures/common.R", local = TRUE)

plot_1C <- function(obj, file = "results/1C_umap.pdf") {
  labels <- c(
    "Hair cell\n(HC)", "Endothelial cell\n(EnC)", "Pericyte\n(PeC)",
    "Macrophage\n(M)", "Melanocyte\n(MeC)", "Spiral ganglion neuron\n(SGN)",
    "Roof epithelial cell\n(REC)", "Glial cell\n(GC)", "Mitotic Fib",
    "Fibroblast\n(Fib)", "Floor epithelial cell\n(FEC)"
  )
  groups <- main_types(obj$maintype_final)
  levels(groups) <- labels
  Idents(obj) <- groups
  p <- DimPlot(obj, cols = setNames(cols1, labels), reduction = "wnn.umap",
               label = TRUE, repel = TRUE) +
    tidydr::theme_dr(xlength = 0.2, ylength = 0.2,
                     arrow = grid::arrow(length = grid::unit(0.2, "inches"), type = "closed")) +
    theme(panel.grid = element_blank(), axis.title = element_text(face = 2, hjust = 0.03),
          legend.position = "none") +
    labs(x = "UMAP 1", y = "UMAP 2",
         title = sprintf("snMultiome-seq (%s nuclei)", format(ncol(obj), big.mark = ",")))
  save_panel(p, file, 8, 7)
}
