source("common.R")
source("figures/style.R")
x <- load_final()
d <- coords(x)
ct <- align_table("results/cytotrace.csv", colnames(x))
d$score <- as.numeric(ct$CytoTRACE2_Score)
order_ct <- c("Lateral_Pro", "Medial_Pro", "DC", "OPC", "IPhC_IBC", "IPC",
              "intermediate_OHC", "intermediate_IHC", "IHC", "OHC")
d$type <- factor(d$type, levels = order_ct)
potency <- c("Differentiated", "Unipotent", "Oligopotent",
             "Multipotent", "Pluripotent", "Totipotent")
p <- ggplot(d, aes(x, y, colour = score)) +
  geom_point(size = 0.6, stroke = 0) + coord_equal() + theme_void() +
  scale_colour_gradientn(colours = rev(RColorBrewer::brewer.pal(11, "Spectral")),
                         limits = c(0, 1), name = "Potency score") + ggtitle("CytoTRACE 2")
q <- ggplot(d, aes(type, score, fill = type)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, size = 0.22, alpha = 0.3) +
  scale_fill_manual(values = cols_dchc) + scale_x_discrete(labels = display) +
  scale_y_continuous(limits = c(0, 1), sec.axis = dup_axis(breaks = (1:6 - 0.5) / 6,
                                                         labels = potency, name = NULL)) +
  labs(x = NULL, y = "Potency score") + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
save_pair(p, q, "S5C", FALSE, 13, 5)
