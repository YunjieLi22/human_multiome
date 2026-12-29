source("figures/embedding.R")
major <- c(Floor_cell = "#FFBF45", Roof_cell = "#C56FF4", Hair_cell = "#289E67")
ggsave("results/S3A_major.pdf", embedding("major", major), width = 6, height = 6)
ggsave("results/S3A_subtypes.pdf", embedding("subtype_merge", cols_reh, TRUE),
       width = 12, height = 6)
