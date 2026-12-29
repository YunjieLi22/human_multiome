source("figures/embedding.R")
d$group <- factor(paste(d$tag, d$new_age),
                  levels = unlist(lapply(levels(d$tag), function(tag) paste(tag, stages))))
palette <- setNames(c("#D83339", "#00AB70", "#DF80D6", "#F8B92B", "#26C4C8", "#327BC5"),
                    levels(d$group))
names_age <- paste(rep(levels(d$tag), each = 3), c(age_label, "10 PCW", "14 PCW", "16 PCW"))
levels(d$group) <- names_age
names(palette) <- names_age
ggsave("results/S3B.pdf", embedding("group", palette), width = 9, height = 7)
