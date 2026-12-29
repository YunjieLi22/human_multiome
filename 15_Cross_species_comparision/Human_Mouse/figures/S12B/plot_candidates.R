# Supplementary renderer for the original selected genes and display values.
library(ggplot2)
source("analysis/00_cell_types.R")

d <- read.delim("data/S12B_expression.tsv", stringsAsFactors = FALSE)
stopifnot(all(c("Species", "CellType", "Gene", "Expression") %in% names(d)),
          setequal(d$Species, c("Human", "Mouse")),
          all(d$CellType %in% type_labels), all(is.finite(d$Expression)),
          !anyDuplicated(d[c("Species", "CellType", "Gene")]))
d$Species <- factor(d$Species, levels = c("Human", "Mouse"))
d$CellType <- factor(d$CellType, levels = rev(unname(type_labels)))
d$Gene <- factor(d$Gene, levels = unique(d$Gene))
p <- ggplot(d, aes(Gene, CellType, fill = Expression)) +
  geom_tile(colour = "grey85", linewidth = 0.2) +
  facet_wrap(~ Species, ncol = 1, scales = "free_x") +
  scale_fill_gradient2(low = "#7dbad7", mid = "white", high = "#e44530") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 0),
                          panel.grid = element_blank())
dir.create("results", showWarnings = FALSE)
ggsave("results/S12B.pdf", p, width = 9, height = 9)
