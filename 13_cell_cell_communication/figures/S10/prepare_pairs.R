# Figure S10 | Shared cell order and pair selection
# Use a fresh copy of the pooled CellChat object.

# 01 | Inspect and reorder the pooled network ----
# Reorder both cell identities and network arrays.
##selected pairs
cluster_info <- data.frame(
  Cluster_ID = seq_along(levels(cellchat@idents)),
  Cluster_Name = levels(cellchat@idents)
)
print(cluster_info)

celltype_order <- c(
  "Mesenchymal_0",
  "Mesenchymal_1",
  "Mesenchymal_3",
  "Mesenchymal_5",
  "Mesenchymal_7",
  "Mesenchymal_4",
  "Mesenchymal_8",
  "Medial_Pro",
  "IPhC_IBC_domain",
  "IHC_domain",
  "Lateral_Pro",
  "PC_DC_domain",
  "OHC_domain",
  "ISC/IDC",
  "KOC",
  "OSC/HeC",
  "RMC1",
  "RMC2",
  "RC",
  "MPC",
  "MC",
  "Neuron"
)

cellchat@idents <- factor(
  as.character(cellchat@idents),
  levels = celltype_order
)
cellchat@net$prob <- cellchat@net$prob[
  celltype_order,
  celltype_order,
  ,
  drop = FALSE
]

cellchat@net$pval <- cellchat@net$pval[
  celltype_order,
  celltype_order,
  ,
  drop = FALSE
]

cellchat@net$count <- cellchat@net$count[
  celltype_order,
  celltype_order,
  drop = FALSE
]

cellchat@net$weight <- cellchat@net$weight[
  celltype_order,
  celltype_order,
  drop = FALSE
]

cluster_info <- data.frame(
  Cluster_ID = seq_along(levels(cellchat@idents)),
  Cluster_Name = levels(cellchat@idents)
)
print(cluster_info)

cluster_colors <- celltype_colors[celltype_order]

# 02 | Pathway and pair extraction ----
# For S10A, set pathways.show to "PTN" and run only the extraction line. Use "EPHA" for S10C.
pathways.show = c("EPHA")#PTN #EPHA #ADGRL
pairLR <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
