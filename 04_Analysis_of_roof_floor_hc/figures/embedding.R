library(ggplot2)
source("figures/style.R")
obj <- joint()
d <- obj[[]]
d$x <- Embeddings(obj, "harmony.umap")[rownames(d), 1]
d$y <- Embeddings(obj, "harmony.umap")[rownames(d), 2]
d$tag <- factor(d$tag, c("snMultiome-seq", "scRNA-seq"))
d$subtype_merge <- factor(d$subtype_merge, levels = types)
if (anyNA(d$subtype_merge)) stop("Review unresolved subtype_merge labels before plotting")
embedding <- function(field, palette, split = FALSE) {
  p <- ggplot(d, aes(x, y, colour = .data[[field]])) +
    geom_point(size = 0.12, stroke = 0) + coord_equal() + theme_void() +
    scale_colour_manual(values = palette, labels = display) +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    theme(legend.position = "bottom", legend.title = element_blank())
  if (split) p <- p + facet_wrap(~ tag, nrow = 1)
  p
}
