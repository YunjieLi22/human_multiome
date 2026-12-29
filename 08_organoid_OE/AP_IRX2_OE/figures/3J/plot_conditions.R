plot_3J <- function(d, file) {
  p <- ggplot(d, aes(x, y, color = celltype)) +
    geom_point(size = 0.24, stroke = 0) + scale_color_manual(values = org_colors) +
    facet_wrap(~condition, nrow = 1) + coord_equal() + theme_void() +
    theme(legend.position = "none", strip.text = element_text(size = 11),
          panel.border = element_rect(fill = NA, colour = "grey55"),
          panel.spacing = grid::unit(3, "mm"))
  ggsave(file, p, width = 13, height = 3.6)
}
