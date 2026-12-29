# Figure S4G | Projected organoid cells on the fetal epithelial reference.
cols_reh <- c(
  RMC1 = "#ff9896", RMC2 = "#c49c94", RPC = "#99df8a", "Mitotic RPC" = "#28a3ff",
  MPC = "#15becf", MC = "#afc7e8", SDC = "#c4b0d5", "Mitotic FPC" = "#1f76b3",
  FPC = "#ff7f0f", "ISC/IDC" = "#d72929", KOC = "#ab40fc", MSDC = "#e377c3",
  RC = "#b6bd61", "OSC/HeC" = "#ffbb78", HC = "#289e67"
)

mapping_plot <- function(ref, query) {
  query$batch <- factor(query$batch, levels = c("con", "NFIB"),
                        labels = c("Control", "NFIB overexpression"))
  ggplot() +
    geom_point(data = ref, aes(UMAP_1, UMAP_2), color = "grey85", size = 0.3, alpha = 0.5) +
    geom_point(data = query, aes(UMAP_1, UMAP_2, color = celltype), size = 0.5, alpha = 0.9) +
    scale_color_manual(values = cols_reh, na.value = "grey50") +
    facet_wrap(~batch, ncol = 2) +
    scale_x_reverse() + scale_y_reverse() + coord_equal() +
    labs(color = "Cell type", caption = "Organoid mapping to fetal epithelial tissue") +
    theme_void() +
    theme(strip.text = element_text(size = 12), legend.position = "right",
          panel.border = element_rect(colour = "grey55", fill = NA),
          panel.spacing = grid::unit(3, "mm"), plot.caption = element_text(hjust = 0.5))
}

plot_S4G <- function(mapped, file = "results/NFIB_OE/S4G_mapping.pdf") {
  ref <- as.data.frame(mapped$reference_xy)
  query <- as.data.frame(Embeddings(mapped$query, "ref.umap")[, 1:2, drop = FALSE])
  names(ref) <- names(query) <- c("UMAP_1", "UMAP_2")
  meta <- mapped$query[[]][rownames(query), , drop = FALSE]
  query$batch <- meta$batch
  query$celltype <- meta$predicted.celltype
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  p <- mapping_plot(ref, query)
  ggsave(file, plot = p, width = 9, height = 4.5)
  invisible(p)
}
