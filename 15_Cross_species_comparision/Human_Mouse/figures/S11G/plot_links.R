# Supplementary renderer. Supply the original link weights.
library(ggplot2)
library(ggalluvial)
source("analysis/00_cell_types.R")

links <- read.delim("data/S11G_links.tsv", stringsAsFactors = FALSE)
types <- unname(type_labels)
stopifnot(all(c("Human", "Mouse", "Weight") %in% names(links)),
          all(links$Human %in% types), all(links$Mouse %in% types),
          is.numeric(links$Weight), all(is.finite(links$Weight)),
          all(links$Weight >= 0), sum(links$Weight) > 0)
links$Human <- factor(links$Human, levels = types)
links$Mouse <- factor(links$Mouse, levels = types)
p <- ggplot(links, aes(axis1 = Human, axis2 = Mouse, y = Weight)) +
  geom_alluvium(aes(fill = Human), width = 0.18, alpha = 0.55) +
  geom_stratum(width = 0.18, fill = "white", colour = "grey50") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = setNames(celltype_color, types)) +
  scale_x_discrete(limits = c("Human", "Mouse"), position = "top", expand = c(0.13, 0)) +
  theme_void() + theme(axis.text.x = element_text(face = "bold"), legend.position = "none")
dir.create("results", showWarnings = FALSE)
ggsave("results/S11G.pdf", p, width = 7, height = 9)
