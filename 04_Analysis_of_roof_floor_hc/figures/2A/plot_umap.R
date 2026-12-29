source("figures/embedding.R")
ggsave("results/2A_umap.pdf", embedding("subtype_merge", cols_reh), width = 9, height = 7)
