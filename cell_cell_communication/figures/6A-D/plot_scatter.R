# Figure 6A-D | Signaling role scatter plots
# Use one fitted age pair per niche. Choose one layout and one export below.

# 01 | Link counts, shared size limits and both scatter plots ----
num.link1 <- rowSums(cellchat1@net$count) +
  colSums(cellchat1@net$count) -
  diag(cellchat1@net$count)

num.link2 <- rowSums(cellchat2@net$count) +
  colSums(cellchat2@net$count) -
  diag(cellchat2@net$count)

# Use the same link-count range for both ages.
weight.MinMax <- range(
  c(num.link1, num.link2),
  na.rm = TRUE
)

weight.MinMax
p1 <- netAnalysis_signalingRole_scatter(
  cellchat1,
  title = "pcw11",
  weight.MinMax = weight.MinMax,
  dot.size = c(4, 9)
)

p1 <- p1 +
  aes(color = labels) +
  scale_color_manual(
    values = celltype_colors,
    drop = TRUE
  )

p2 <- netAnalysis_signalingRole_scatter(
  cellchat2,
  title = "pcw16",
  weight.MinMax = weight.MinMax,
  dot.size = c(4, 9)
)

p2 <- p2 +
  aes(color = labels) +
  scale_color_manual(
    values = celltype_colors,
    drop = TRUE
  )
p1+p2

# 02 | Choose one layout ----
# Choose the first line for SV, RMC and Floor, or the second for SGN.
p = p1+p2
p <- p1 / p2

# 03 | 6D | SGN export ----
ggsave(
  "E:\\human multiome\\pictures\\new\\cellchat\\SGN/SGN_scatter.pdf",
  plot = p,
  width = 127,
  height = 190.854,
  units = "mm"
)

# 04 | 6A | SV export ----
ggsave(
  "E:\\human multiome\\pictures\\new\\cellchat\\SV/SV_scatter.pdf",
  plot = p,
  width = 210,
  height = 100,
  units = "mm"
)

# 05 | 6C | Floor export ----
ggsave(
  "E:\\human multiome\\pictures\\new\\cellchat\\Floor/Floor_scatter.pdf",
  plot = p,
  width = 230,
  height = 110,
  units = "mm"
)

# 06 | 6B | RMC export ----
ggsave(
  "E:\\human multiome\\pictures\\new\\cellchat\\RMC/RMC_scatter.pdf",
  plot = p,
  width = 235,
  height = 110,
  units = "mm"
)
