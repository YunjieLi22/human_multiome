library(Seurat)
library(Signac)
library(harmony)
source("common.R")

# Apply the stage-specific rules in their original order.
reh_11_scRNA <- readRDS("results/sc11_map.rds")
reh_11_scRNA$subtype <- reh_11_scRNA$predicted.cluster
reh_11_scRNA$clusters <- as.character(reh_11_scRNA$seurat_clusters)

reh_11_scRNA$subtype_new <- as.character(reh_11_scRNA$seurat_clusters)
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "4"] <- "ISC/IDC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new %in% c("2", "6")] <- "KOC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new %in% c("0", "12")] <- "OSC/HeC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "3"] <- "SDC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype == "MSDC"] <- "MSDC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "9" & colnames(reh_11_scRNA) %in% gate("sc_105")] <- "KOC"
reh_11_scRNA$subtype_new[ colnames(reh_11_scRNA) %in% gate("sc_106")] <- "MSDC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "1"] <- "FPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "10"] <- "RPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "14"] <- "RMC2"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype == "MPC"] <- "MPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype == "RMC1"] <- "RMC1"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype == "RMC2"] <- "RMC2"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "7"] <- "MPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$clusters == "12"] <- "RC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "9"] <- "Mitotic FPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "8"] <- "Mitotic RPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "15" & reh_11_scRNA$maintype_new == "Floor_cell"] <- "Mitotic FPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "15" & reh_11_scRNA$maintype_new == "Roof_cell"] <- "Mitotic RPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "15"] <- "Mitotic FPC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "5"] <- "RMC2"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "13"] <- "RC"
reh_11_scRNA$subtype_new[reh_11_scRNA$subtype_new == "11"] <- "HC"

reh_14_scRNA <- readRDS("results/sc14_map.rds")
reh_14_scRNA$subtype <- reh_14_scRNA$predicted.cluster
reh_14_scRNA$subtype_new <- as.character(reh_14_scRNA$seurat_clusters)

reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "8"] <- "HC"
reh_14_scRNA$subtype_new[colnames(reh_14_scRNA) %in% gate("sc_216") & reh_14_scRNA$maintype_new == "Floor_cell"] <- "Mitotic FPC"
reh_14_scRNA$subtype_new[colnames(reh_14_scRNA) %in% gate("sc_217") & reh_14_scRNA$maintype_new == "Roof_cell"] <- "Mitotic RPC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "9"] <- "SDC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new %in% c("5", "0")] <- "KOC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "1"] <- "OSC/HeC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "12"] <- "RC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "2"] <- "ISC/IDC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "11"] <- "ISC/IDC"
reh_14_scRNA$subtype_new[colnames(reh_14_scRNA) %in% gate("sc_224")] <- "MSDC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new %in% c("3", "7") & reh_14_scRNA$maintype_new == "Floor_cell"] <- "FPC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new %in% c("3", "7") & reh_14_scRNA$maintype_new == "Roof_cell"] <- "RPC"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "4"] <- "RMC1"
reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "10"] <- "RMC2"
reh_14_scRNA$subtype_new[colnames(reh_14_scRNA) %in% gate("sc_229")] <- "RMC2"

reh_14_scRNA$subtype_new[reh_14_scRNA$subtype_new == "6"] <- "MPC"

genes <- c("ESRRB", "STAC", "SLC22A3")
cells_mpc <- colnames(reh_14_scRNA)[reh_14_scRNA$subtype_new == "MPC"]
expr <- GetAssayData(
  reh_14_scRNA,
  assay = "RNA",
  layer = "data"
)[genes, cells_mpc, drop = FALSE]
n_expr <- Matrix::colSums(expr > 0)
cells_mc <- names(n_expr[n_expr >= 2])
reh_14_scRNA$subtype_new[cells_mc] <- "MC"

reh_16_scRNA <- readRDS("results/sc16_map.rds")
reh_16_scRNA$subtype <- as.character(reh_16_scRNA$predicted.cluster)
reh_16_scRNA$subtype[reh_16_scRNA$maintype_new == "Hair_cell"] <- "HC"

reh_16_scRNA$subtype_new <- as.character(reh_16_scRNA$seurat_clusters)
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "6"] <- "HC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_355")] <- "HC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_356")] <- "SDC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new %in% c("1", "3", "5", "")] <- "KOC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_358")] <- "MSDC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_359") & reh_16_scRNA$subtype == "ISC/IDC"] <- "ISC/IDC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_360")] <- "MPC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "11"] <- "MC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "10"] <- "OSC/HeC"
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% gate("sc_363") & reh_16_scRNA$maintype_new == "Floor_cell"] <- "OSC/HeC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "2" & reh_16_scRNA$maintype_new == "Roof_cell"] <- "RPC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "2" & reh_16_scRNA$maintype_new == "Floor_cell"] <- "FPC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new %in% c("12","13" )] <- "RC"

# Identify cycling cells before changing the cluster 8 label.
cells_8 <- colnames(reh_16_scRNA)[reh_16_scRNA$subtype_new == "8"]
expr <- GetAssayData(reh_16_scRNA, assay = "RNA", layer = "data")[
  c("DIAPH3", "TOP2A", "MKI67"), cells_8, drop = FALSE
]
cells_target <- cells_8[Matrix::colSums(expr > 0) >= 2]
reh_16_scRNA$subtype_new[colnames(reh_16_scRNA) %in% cells_target & reh_16_scRNA$maintype_new == "Floor_cell"] <- "Mitotic FPC"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "4"] <- "RMC1"
reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new == "7"] <- "RMC2"

reh_16_scRNA$subtype_new[reh_16_scRNA$subtype_new %in% c("2", "8")] <- "test"

saveRDS(reh_11_scRNA, "results/sc11.rds")
saveRDS(reh_14_scRNA, "results/sc14.rds")
saveRDS(reh_16_scRNA, "results/sc16.rds")
