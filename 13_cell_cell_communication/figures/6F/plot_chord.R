# Figure 6F | Floor chord diagram
# Floor niche: three fibroblast senders and nine receivers.

# 01 | Pooled group IDs, probability cap and selected pairs ----
# The probability cap modifies the active CellChat object.
cluster_info <- data.frame(
  Cluster_ID = seq_along(levels(cellchat@idents)),
  Cluster_Name = levels(cellchat@idents)
)
print(cluster_info)

range(cellchat@net$prob, na.rm = TRUE)

cellchat@net$prob[cellchat@net$prob > 0.3] <- 0.3

genes <- c(
  "FLRT2_UNC5C",
  "FLRT2_ADGRL3",

  "FLRT2_UNC5D",  "FLRT2_UNC5C",
  "TENM3_ADGRL3",
  "FLRT2_ADGRL2",
  "TENM2_ADGRL2",

  "TENM2_ADGRL2",
  "TENM2_ADGRL3",
  "FLRT2_UNC5D"
)
genes = unique(genes)
cellchat_pairs <- data.frame(
  interaction_name = genes
)

# 02 | Floor cell-pair order ----
orders <- c(
  "Mesenchymal_0-Medial_Pro",
  "Mesenchymal_0-IPhC_IBC_domain",
  "Mesenchymal_0-IHC_domain",
  "Mesenchymal_0-Lateral_Pro",
  "Mesenchymal_0-PC_DC_domain",
  "Mesenchymal_0-OHC_domain",
  "Mesenchymal_0-ISC/IDC",
  "Mesenchymal_0-KOC",
  "Mesenchymal_0-OSC/HeC",

  "Mesenchymal_1-Medial_Pro",
  "Mesenchymal_1-IPhC_IBC_domain",
  "Mesenchymal_1-IHC_domain",
  "Mesenchymal_1-Lateral_Pro",
  "Mesenchymal_1-PC_DC_domain",
  "Mesenchymal_1-OHC_domain",
  "Mesenchymal_1-ISC/IDC",
  "Mesenchymal_1-KOC",
  "Mesenchymal_1-OSC/HeC",

  "Mesenchymal_3-Medial_Pro",
  "Mesenchymal_3-IPhC_IBC_domain",
  "Mesenchymal_3-IHC_domain",
  "Mesenchymal_3-Lateral_Pro",
  "Mesenchymal_3-PC_DC_domain",
  "Mesenchymal_3-OHC_domain",
  "Mesenchymal_3-ISC/IDC",
  "Mesenchymal_3-KOC",
  "Mesenchymal_3-OSC/HeC"
)

# 03 | Senders, receivers and LR pairs ----
senders <- c(
  "Mesenchymal_0",
  "Mesenchymal_1",
  "Mesenchymal_3"
)

receivers <- c(
  "Medial_Pro",
  "IPhC_IBC_domain",
  "IHC_domain",
  "Lateral_Pro",
  "PC_DC_domain",
  "OHC_domain",
  "ISC/IDC",
  "KOC",
  "OSC/HeC"
)

sector_order <- c(senders, receivers)

grid.col <- celltype_colors[sector_order]

lr_pairs <- c(
  "FLRT2_UNC5C",
  "FLRT2_ADGRL3",
  "FLRT2_UNC5D",
  "TENM3_ADGRL3",
  "FLRT2_ADGRL2",
  "TENM2_ADGRL2",
  "TENM2_ADGRL3"
)

# 04 | Bubble data and chord links ----
# Pass the selected senders and receivers directly to CellChat.
df_bubble <- netVisual_bubble(
  cellchat,
  sources.use = senders,
  targets.use = receivers,
  remove.isolate = FALSE,
  pairLR.use = cellchat_pairs,
  dot.size.min = 1,
  dot.size.max = 3,
  thresh = 1,
  return.data = TRUE
)

df_comm <- df_bubble$communication %>%
  mutate(
    cell_pair = paste(source, target, sep = "-"),
    LR_pair = gsub(" - ", "_", interaction_name_2)
  )

# Keep only the selected Floor routes and LR pairs.
df_chord <- df_comm %>%
  filter(
    cell_pair %in% orders,
    LR_pair %in% genes
  ) %>%
  select(
    source,
    target,
    interaction_name_2,
    LR_pair,
    prob,
    pval
  )

lr_colors <- c(
  "#E64B35",
  "#4DBBD5",
  "#00A087",
  "#3C5488",
  "#F39B7F",
  "#8491B4",
  "#B09C85"
)

names(lr_colors) <- genes

link_colors <- lr_colors[df_chord$LR_pair]

df_chord <- df_chord %>%
  group_by(
    source,
    target,
    LR_pair
  ) %>%
  summarise(
    prob = max(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(
    is.finite(prob),
    prob > 0
  )

# Check that the grouped links still match the order of link_colors.
if (nrow(df_chord) == 0) {
  stop("df_chord 没有匹配到通讯记录，无法绘制弦图。")
}

# 05 | Chord diagram and legend ----
chord_data <- df_chord %>%
  select(source, target, prob)

circos.clear()

pdf(
  "E:/human multiome/pictures/new/cellchat/CellChat_ChordDiagram.pdf",
  width = 12,
  height = 12
)

circos.par(
  start.degree = 90,
  gap.after = c(
    rep(5, length(senders) - 1),
    15,
    rep(3, length(receivers) - 1),
    15
  ),
  track.margin = c(0.01, 0.01),
  cell.padding = c(0, 0, 0, 0)
)

chordDiagram(
  x = chord_data,
  order = sector_order,
  grid.col = grid.col,
  col = link_colors,
  transparency = 0.15,
  directional = 1,
  direction.type = "arrows",
  link.arr.type = "big.arrow",
  link.arr.length = 0.08,
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.15),
  scale = FALSE,
  reduce = 0
)

circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {

    sector_name <- get.cell.meta.data("sector.index")
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")

    circos.text(
      x = mean(xlim),
      y = ylim[1] + 0.1,
      labels = sector_name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.65
    )
  },
  bg.border = NA
)

legend(
  "bottomleft",
  legend = genes,
  col = lr_colors[genes],
  lwd = 3,
  title = "Ligand-Receptor pairs",
  cex = 0.8,
  bty = "n"
)

dev.off()

circos.clear()
