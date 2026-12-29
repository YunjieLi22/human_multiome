# Use the manuscript term selection and original unadjusted P values.
library(ggplot2)
source("figures/style.R")
d <- read.delim("data/GO.tsv")
stopifnot(all(c("celltype", "term", "pvalue") %in% names(d)),
          all(d$pvalue > 0 & d$pvalue <= 1))
d$celltype[d$celltype == "LSDC"] <- "SDC"
d$celltype <- factor(d$celltype, types)
d$row <- factor(seq_len(nrow(d)), levels = rev(seq_len(nrow(d))))
p <- ggplot(d, aes(-log10(pvalue), row, fill = celltype)) +
  geom_col() + geom_text(aes(x = 0, label = term), hjust = 0, size = 3) +
  facet_grid(celltype ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(celltype = display)) +
  scale_fill_manual(values = cols_reh) + scale_x_continuous(expand = expansion(mult = c(0, .35))) +
  labs(x = "-log10(P value)", y = NULL, title = "GO enrichment") +
  theme_classic() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    strip.background = element_blank(), strip.text.y.left = element_text(angle = 45),
    legend.position = "none")
ggsave("results/S3_GO.pdf", p, width = 8, height = 9)
