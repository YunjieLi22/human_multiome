# Figure S10A | PTN - PTPRZ1
# Confirm that row 1 of the PTN table is PTN_PTPRZ1.

# 01 | Original PTN pair selection ----
LR.show <- pairLR[1,]#PTN_PTPRZ1

# 02 | Original chord call | source 5 to targets 19–21 ----
netVisual_individual(cellchat, signaling = pathways.show,
                     pairLR.use = LR.show,
                     sources.use = c(5),
                     targets.use =  c(19,20,21),
                     layout = "chord", color.use = cluster_colors)
