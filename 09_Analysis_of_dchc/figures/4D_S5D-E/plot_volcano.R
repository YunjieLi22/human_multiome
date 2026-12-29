source("figures/style.R")
library(ggrepel)

volcano <- function(panel, left, right, colours, selected) {
  m <- read.csv(sprintf("results/markers/%s_all.csv", panel))
  # Preserve the asymmetric plotting thresholds from Figure4.R.
  m$side <- "Other"
  m$side[m$p_val < 0.05 & m$avg_log2FC > 0.58] <- right
  m$side[m$p_val_adj < 0.05 & m$avg_log2FC < -0.58] <- left
  m$height <- -log10(pmax(m$p_val_adj, .Machine$double.xmin))
  m <- m[order(m$side != "Other"), ]
  p <- ggplot(m, aes(avg_log2FC, height, colour = side)) +
    geom_point(size = 1) +
    scale_colour_manual(values = setNames(c("grey85", colours), c("Other", left, right)),
                        breaks = c(left, right)) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = 2, colour = "grey55") +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey55") +
    geom_text_repel(data = subset(m, gene %in% selected & side != "Other"),
                    aes(label = gene), colour = "black", fontface = "italic", size = 2.6,
                    seed = 1, max.overlaps = 30, min.segment.length = 0) +
    labs(x = expression(Log[2]~"fold change"), y = expression(-Log[10]~italic(P)[adj]),
         title = if (panel == "4D") "10-11 PCW" else NULL, colour = NULL) +
    theme_classic() + theme(legend.position = "top", plot.title = element_text(hjust = 0.5))
  save_panel(p, panel, 6, 5.5)
}
early <- c(
  "TRPC5", "CDH2", "ABCA5", "ATP8A1",
  "GRIA1", "MSR1", "TBX2", "AKNAD1",
  "MRE11", "SPOCK1", "BRIP1",
  "ABCA10", "LYPD6", "EBF3", "LYPD6B",
  "EBF1", "PBX1", "LMX1A", "EFNA5",
  "FGFR3", "ADAM12", "GNA14", "RGS7",
  "EPS8", "FST", "EMX2OS", "PLPPR1",
  "NECTIN3", "PTPRZ1", "UNC5C", "EMX2",
  "ADAMTSL1", "RGS6", "GATA3", "CDH20", "PROX1"
)

hair <-  c(
  "BMPR1B", "BRIP1", "TBX2", "PLPPR5", "CTNNA2",
  "SNTG1", "BCAT1", "CA10", "ANO4", "POU4F1",
  "GNA14", "LMX1A", "BCL11B", "FGF13", "STUM",
  "CACNA1A", "RALGAPA2", "RASSF6", "VOPP1", "GRK5",
  "CDH1", "CDH4", "TNR", "MCC", "PIEZO2",
  "RP1", "EFNA5", "SEZ6L",
  "GALNTL6", "FIGN", "TAFA4", "FRAS1", "AMPH", "DOCK4"
)

support <- c(
  "CDH20", "ITGA8", "PCDH9", "SNTG1", "LRRTM4",
  "SEMA3C", "PHACTR1", "RELN", "PXDNL", "CDH2",
  "TBX2", "EPHA5", "PRDM16", "ANO1", "LYPD6",
  "BNC2", "LYPD6B", "BRIP1", "FGF10", "STUM",
  "PCDH15", "BAMBI", "IGFBP3", "PTPRZ1", "TNS1",
  "NECTIN3", "ADAMTS12", "GNA14-AS1", "FGFR3",
  "TMEM132B", "GNA14", "RGS7", "PROX1",
  "PROX1-AS1", "HEY2"
)
volcano("4D", "Lateral Pro", "Medial Pro", c("#15becf", "#8c564c"), early)
volcano("S5D", "PC/DC", "IPhC/IBC", c("#629061", "#b1d2e0"), support)
volcano("S5E", "OHC", "IHC", c("#85f846", "#e34036"), hair)
