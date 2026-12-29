source("common.R")
source("figures/style.R")
x <- load_final(motifs = TRUE)
d <- coords(x)
lookup <- read.csv("results/motif_data_all.csv")
motif <- lookup$motif_name[toupper(lookup$gene_name) == "SOX2"]
stopifnot(length(motif) == 1L)
d$rna <- as.numeric(LayerData(x, assay = "RNA", layer = "data")["SOX2", colnames(x)])
d$deviation <- as.numeric(LayerData(x, assay = "chromvar", layer = "data")[motif, colnames(x)])
plot_feature <- function(v, label, palette, limits) {
  ggplot(d, aes(x, y, colour = .data[[v]])) +
    geom_point(size = 0.75, stroke = 0) + coord_equal() + theme_void() +
    scale_colour_gradientn(colours = palette, limits = limits, oob = scales::squish, name = label)
}
rna <- plot_feature("rna", "Expression", c("grey90", rev(viridisLite::magma(64))), c(0, 4))
mot <- plot_feature("deviation", "Motif deviation",
                    c("#330166", "#3a4586", "#5b8f85", "#8acb5f", "#f7c339"), c(0.1, 1.5))
save_pair(rna + ggtitle("SOX2"), mot, "S5B", TRUE, 5, 7)
