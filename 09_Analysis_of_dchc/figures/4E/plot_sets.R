source("common.R")
source("figures/4E/genes.R")
library(ggplot2)

sets <- list("Lateral set 1" = lateral1, "Lateral set 2" = lateral2,
             "Medial set 1" = medial1, "Medial set 2" = medial2)
genes <- unlist(sets, use.names = FALSE)
groups <- c("All OHC", "All PC/DC", "10-11 PCW Lateral Pro", "10-11 PCW Medial Pro",
            "All IPhC/IBC", "All IHC")
x <- load_final()
y <- as.character(x$newtype_final)
g <- rep(NA_character_, ncol(x))
g[y == "OHC"] <- groups[1]
g[y %in% c("OPC", "DC")] <- groups[2]
g[y == "Lateral_Pro" & x$stage == "11"] <- groups[3]
g[y == "Medial_Pro" & x$stage == "11"] <- groups[4]
g[y %in% c("IPhC_IBC", "IPC")] <- groups[5]
g[y == "IHC"] <- groups[6]
stopifnot(setequal(na.omit(g), groups))
keep <- !is.na(g)
x <- subset(x, cells = colnames(x)[keep])
Idents(x) <- factor(g[keep], levels = groups)
missing <- setdiff(genes, rownames(x))
if (length(missing)) warning("Missing genes: ", paste(missing, collapse = ", "))
d <- DotPlot(x, features = intersect(genes, rownames(x)), assay = "RNA")$data
key <- data.frame(gene = genes, block = factor(rep(names(sets), lengths(sets)), levels = names(sets)))
d <- merge(d, key, by.x = "features.plot", by.y = "gene")
d$features.plot <- factor(d$features.plot, levels = unique(genes))
d$id <- factor(d$id, levels = rev(groups))
write.csv(d, "results/4E_expression.csv", row.names = FALSE)
p <- ggplot(d, aes(features.plot, id, colour = avg.exp.scaled, size = pct.exp)) +
  geom_point() + facet_grid(~block, scales = "free_x", space = "free_x", switch = "x") +
  scale_colour_gradientn(colours = c("#69b2d5", "#b8d2d4", "#f3f5cf", "#de6350", "#d32130"),
                         limits = c(-2, 2), oob = scales::squish, name = "Average expression") +
  scale_radius(limits = c(0, 100), breaks = seq(0, 100, 25), range = c(0, 4),
               name = "Percent expressed") +
  labs(x = NULL, y = NULL) + theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, face = "italic", size = 7),
        strip.placement = "outside", strip.background = element_blank(),
        panel.grid = element_blank(), legend.position = "bottom")
ggsave("results/figures/4E.pdf", p, width = 21, height = 4.5)
