# Figure S10C | EFNA5 - EPHA5
# Confirm that row 23 of the EPHA table is EFNA5_EPHA5.

# 01 | Original EPHA pair selection ----
LR.show <- pairLR[23,]#EFNA5_EPHA5

# 02 | Original chord call | sources 6–7 to target 22 ----
netVisual_individual(cellchat, signaling = pathways.show,
                     pairLR.use = LR.show,
                     sources.use = c(6,7),
                     targets.use =  c(22),
                     layout = "chord", color.use = cluster_colors)
