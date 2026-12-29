library(ggplot2)
source("figures/style.R")
m <- joint()[[]]
stopifnot(all(m$subtype_merge %in% types))
m$tag <- factor(m$tag, c("snMultiome-seq", "scRNA-seq"))
m$age <- factor(m$new_age, stages)
m$type <- factor(m$subtype_merge, types)
counts <- as.data.frame(with(m, table(tag, age, type)))
write.csv(counts, "results/S3C_counts.csv", row.names = FALSE)
p <- ggplot(counts, aes(age, Freq, fill = type)) +
  geom_col(position = "fill", width = 0.8) + facet_wrap(~ tag) +
  scale_fill_manual(values = cols_reh, labels = display) +
  scale_y_continuous(labels = scales::percent) + scale_x_discrete(labels = age_label) +
  labs(x = NULL, y = "Cell type proportion", fill = NULL) +
  theme_bw() + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("results/S3C.pdf", p, width = 8, height = 5)
