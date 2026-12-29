library(Seurat)
library(Signac)
library(harmony)
source("common.R")

# Optional rules for the original independently clustered stage objects.
# Apply only to objects with the matching historical cluster numbering.
annotate_11 <- function(reh_11) {
  cluster2subtype <- c(
    "KOC",
    "OSC/HeC",
    "RMC1",
    "RMC2",
    "FPC",
    "RPC",
    "ISC/IDC",
    "SDC",
    "MPC",
    "FPC",
    "RC",
    "MSDC",
    "MSDC",
    "Mitotic RPC",
    "OSC/HeC",
    "Mitotic FPC",
    "HC Pro"
  )

  cluster_char <- as.character(reh_11$seurat_clusters)
  cluster_index <- as.numeric(cluster_char) + 1

  reh_11$subtype <- cluster2subtype[cluster_index]
  reh_11$subtype[colnames(reh_11) %in% gate("multi_271")] <- "HC Pro"
  reh_11$subtype[colnames(reh_11) %in% gate("multi_272")] <- "SDC"
  reh_11$subtype[colnames(reh_11) %in% gate("multi_273")] <- "MPC"
  rna_data <- GetAssayData(reh_11, assay = "RNA", layer = "data")
  hc_pro_cells <- colnames(reh_11)[
    colnames(reh_11) %in% gate("multi_282") &
      ((rna_data["FGF20", ] > 0 & rna_data["ATOH1", ] > 0) |
         (rna_data["FGF20", ] > 0 & rna_data["HES6", ] > 0))
  ]

  reh_11$subtype[colnames(reh_11) %in% hc_pro_cells] <- "HC Pro"

  mc_cells <- colnames(reh_11)[
    reh_11$subtype == "MPC" &
      GetAssayData(reh_11, assay = "RNA", layer = "data")["ESRRB", ] > 0
  ]
  reh_11$subtype[mc_cells] <- "MC"
  reh_11
}

annotate_14 <- function(reh_14) {
  cluster2subtype <- c(
    "KOC",
    "ISC/IDC",
    "FPC",
    "KOC",
    "RMC1",
    "RMC2",
    "OSC/HeC",
    "SDC",
    "MPC",
    "KOC",
    "RPC",
    "RC",
    "MSDC",
    "HC",
    "Mitotic RPC",
    "Mitotic FPC",
    "RMC2"
  )

  cluster_char <- as.character(reh_14$seurat_clusters)
  cluster_index <- as.numeric(cluster_char) + 1

  reh_14$subtype <- cluster2subtype[cluster_index]
  mpc_cells <- WhichCells(reh_14, expression = subtype == "MPC")

  expr_mat <- GetAssayData(reh_14, assay = "RNA", layer = "data")
  mc_cells <- mpc_cells[
    expr_mat["STAC", mpc_cells] > 0 &
      expr_mat["SLC22A3", mpc_cells] > 0
  ]
  reh_14$subtype[mc_cells] <- "MC"
  reh_14
}

annotate_16 <- function(reh_16) {
  cluster2subtype <- c(
    "KOC",
    "ISC/IDC",
    "FPC",
    "KOC",
    "RMC1",
    "RMC2",
    "OSC/HeC",
    "SDC",
    "MPC",
    "MSDC",
    "RPC",
    "RC",
    "MSDC",
    "HC",
    "Mitotic RPC",
    "Mitotic FPC"
  )

  cluster_char <- as.character(reh_16$seurat_clusters)
  cluster_index <- as.numeric(cluster_char) + 1

  reh_16$subtype <- cluster2subtype[cluster_index]
  reh_16$subtype[colnames(reh_16) %in% gate("multi_336")] <- "MC"
  reh_16
}

annotate_17 <- function(reh_17) {
  reh_17 <- FindMultiModalNeighbors(
    object = reh_17,
    reduction.list = list("harmony", "harmony.lsi"),
    dims.list = list(1:40, 2:40)
  )

  reh_17 <- RunUMAP(
    reh_17,
    nn.name = "weighted.nn",
    reduction.name = "wnn.umap"
  )

  reh_17 <- FindClusters(
    reh_17,
    graph.name = "wsnn",
    resolution = 0.4
  )

  reh_17$subtype <- as.character(Idents(reh_17))
  reh_17$subtype[reh_17$maintype == "Hair_cell"] <- "HC"
  reh_17$subtype[reh_17$subtype == "8"] <- "SDC"
  reh_17
}

# Optional batch-specific refinements from the historical reference objects.
refine_14 <- function(reh_14_combine, reh_14) {
  reh_14_combine$subtype <- as.character(Idents(reh_14_combine))
  reh_14_combine$orig.tag <- NA_character_
  cells_14 <- colnames(reh_14)
  reh_14_combine$subtype[cells_14] <- reh_14$subtype

  reh_14_combine$orig.tag[reh_14_combine$batch == "pcw14"] = "pcw14"
  reh_14_combine$orig.tag[reh_14_combine$batch %in% c("pcw14_2", "pcw14_3", "pcw14_4")] = "pcw14_new"

  cluster_to_celltype <- c(
    "0" = "KOC",
    "1" = "KOC",
    "2" = "RMC1",
    "3" = "ISC/IDC",
    "4" = "OSC/HeC",
    "5" = "FPC",
    "6" = "SDC",
    "7" = "RMC2",
    "8" = "RPC",
    "9" = "FPC",
    "10" = "MPC",
    "11" = "OSC/HeC",
    "12" = "HC",
    "13" = "RC",
    "14" = "Mitotic RPC",
    "15" = "MSDC",
    "16" = "RMC2",
    "17" = "SDC"
  )

  digital_cells <- which(reh_14_combine$subtype %in% c("0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17"))
  reh_14_combine$subtype[digital_cells] <-
    cluster_to_celltype[as.character(reh_14_combine$subtype[digital_cells])]
  reh_14_combine$subtype[colnames(reh_14_combine) %in% gate("multi_464") ] <- "Mitotic FPC"

  reh_14_combine$subtype[reh_14_combine$subtype == "MC" & reh_14_combine$orig.tag == "pcw14_new"] <- "MPC"
  mpc_cells <- WhichCells(reh_14_combine, expression = subtype == "MPC")
  expr_mat <- GetAssayData(reh_14_combine, assay = "RNA", layer = "data")  # log-normalized
  mc_cells <- mpc_cells[
    (expr_mat["ESRRB", mpc_cells] > 0 & expr_mat["STAC", mpc_cells] > 0) |
      (expr_mat["ESRRB", mpc_cells] > 0 & expr_mat["SLC22A3", mpc_cells] > 0) |
      (expr_mat["STAC", mpc_cells] > 0 & expr_mat["SLC22A3", mpc_cells] > 0)
  ]
  reh_14_combine$subtype[mc_cells] <- "MC"
  reh_14_combine
}

refine_16 <- function(reh_16, reh_16_old) {
  reh_16 <- FindMultiModalNeighbors(
    object = reh_16,
    reduction.list = list("harmony", "harmony.lsi"),
    dims.list = list(1:40, 2:40)
  )

  reh_16 <- RunUMAP(
    reh_16,
    nn.name = "weighted.nn",
    reduction.name = "wnn.umap"
  )

  reh_16 <- FindClusters(
    reh_16,
    graph.name = "wsnn",
    resolution = 0.4
  )
  reh_16$subtype <- as.character(reh_16$seurat_clusters)

  common_cells = intersect(colnames(reh_16_old), colnames(reh_16))
  reh_16$subtype[common_cells] <- reh_16_old$subtype[common_cells]

  reh_16$subtype[reh_16$subtype %in% c("8", "15") ] <- "HC"
  reh_16$subtype[reh_16$subtype %in% c("5", "13") ] <- "SDC"
  reh_16$subtype[reh_16$subtype %in% c("4") ] <- "ISC/IDC"
  reh_16$subtype[reh_16$subtype %in% c("9") ] <- "MSDC"
  reh_16$subtype[reh_16$subtype %in% c("3", "6") ] <- "OSC/HeC"
  reh_16$subtype[reh_16$subtype %in% c("11") ] <- "RC"
  reh_16$subtype[reh_16$subtype %in% c("0", "7", "2") ] <- "KOC"
  reh_16
}
