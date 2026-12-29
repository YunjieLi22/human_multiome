source("common.R")
source("figures/style.R")
library(ggrepel)

d <- coords(load_final())
p <- ggplot(d, aes(x, y, colour = type)) +
  geom_point(size = 0.38, stroke = 0) +
  scale_colour_manual(values = cols_dchc, labels = display) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  coord_equal() + theme_void() + theme(legend.title = element_blank())
save_panel(p + facet_wrap(~ age, nrow = 1), "4B", 14, 4.5)
centres <- aggregate(cbind(x, y) ~ type, data = d, FUN = median)
centres$label <- display[as.character(centres$type)]
labelled <- p + geom_text_repel(data = centres, aes(label = label), colour = "black",
                                seed = 1, max.overlaps = Inf, min.segment.length = 0) +
  theme(legend.position = "none")
save_panel(labelled, "S5A", 6, 5)
