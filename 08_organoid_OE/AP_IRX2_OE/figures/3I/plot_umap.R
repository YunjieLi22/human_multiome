org_colors <- setNames(c("#FF905F", "#FB8072", "#80B6E0", "#1674B5",
                         "#A2417C", "#EF251E", "#CC9FBC"), cell_types)
plot_3I <- function(d, file) {
  mids <- aggregate(cbind(x, y) ~ celltype, d, median)
  p <- ggplot(d, aes(x, y)) + geom_point(aes(color = celltype), size = 0.2, stroke = 0) +
    scale_color_manual(values = org_colors) + coord_equal() + theme_classic() +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank()) +
    ggrepel::geom_text_repel(data = mids, aes(label = celltype), size = 3, seed = 1, max.overlaps = Inf)
  pdf(file, width = 12, height = 4, useDingbats = FALSE)
  on.exit(dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3)))
  print(p, vp = grid::viewport(layout.pos.col = 1))
  genes <- c("MYO7A", "MYO15A")
  for (i in 1:2) {
    gene <- genes[i]
    q <- ggplot(d[order(d[[gene]]), ], aes(x, y)) +
      geom_point(aes(color = .data[[gene]]), size = 0.2, stroke = 0) +
      scale_color_gradientn("Expression", colors = c("#6755AA", "#68B8C8", "#FFFFBE",
                            "#F68A57", "#C9213B"), limits = c(0, 4), oob = scales::squish) +
      coord_equal() + theme_void() + ggtitle(gene) +
      theme(plot.title = element_text(face = "italic", hjust = 0.5),
            legend.position = if (i == 2) "right" else "none")
    print(q, vp = grid::viewport(layout.pos.col = i + 1))
  }
  grid::popViewport()
}
