library(Seurat)
library(Signac)
library(harmony)
source("common.R")

reh <- readRDS("results/wnn.rds")
reh$new_age <- stage(reh$new_age)
# Transfer the two curated reference annotations before applying cluster rules.
reh$subtype <- as.character(Idents(reh))

reh_16 <- readRDS("data/multiome/reh_16_combine_new.rds")
common_cells <- intersect(colnames(reh), colnames(reh_16))
reh$subtype[match(common_cells, colnames(reh))] <-
  as.character(reh_16$subtype_new1)[match(common_cells, colnames(reh_16))]

reh_14 <- readRDS("data/multiome/reh_14_combine_new.rds")
common_cells <- intersect(colnames(reh), colnames(reh_14))
reh$subtype[match(common_cells, colnames(reh))] <-
  as.character(reh_14$subtype_new)[match(common_cells, colnames(reh_14))]

reh$subtype[as.character(reh$seurat_clusters) == "8" & reh$new_age %in% c("pcw14", "pcw16_17")] <- "HC"
reh$subtype[as.character(reh$seurat_clusters) == "15" & colnames(reh) %in% gate("multi_108")] <- "Mitotic RPC"
reh$subtype[
  as.character(reh$seurat_clusters) == "15" &
    reh$subtype != "Mitotic RPC"
] <- "Mitotic FPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("10", "19", "18")] <- "SDC"
reh$subtype[as.character(reh$seurat_clusters) == "16"] <- "MSDC"
reh$subtype[as.character(reh$seurat_clusters) == "1" & reh$age %in% c("pcw14", "pcw16")] <- "OSC/HeC"
reh$subtype[as.character(reh$seurat_clusters) == "4" & reh$age %in% c("pcw14", "pcw16")] <- "ISC/IDC"
reh$subtype[as.character(reh$seurat_clusters) == "0" & reh$age %in% c("pcw14", "pcw16")] <- "KOC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("14", "17") & reh$age %in% c("pcw14", "pcw16")] <- "RPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("12", "1")] <- "OSC/HeC"
reh$subtype[as.character(reh$seurat_clusters) == "13"] <- "RC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("14", "17") ] <- "RPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("2", "5", "9")] <- "FPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("4", "21") & reh$age %in% c("pcw17")] <- "ISC/IDC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("4") & reh$age %in% c("pcw11")] <- "ISC/IDC"
reh$subtype[colnames(reh) %in% gate("multi_125") & reh$subtype == "3" & reh$age == "pcw11"] <- "ISC/IDC"
reh$subtype[colnames(reh) %in% gate("multi_126") & reh$age == "pcw11"] <- "ISC/IDC"
reh$subtype[as.character(reh$seurat_clusters) == "26"] <- "FPC"
reh$subtype[colnames(reh) %in% gate("multi_128") ] <- "MSDC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("0", "3", "20", "21", "24", "25")] <- "KOC"
reh$subtype[colnames(reh) %in% gate("multi_130") ] <- "RPC"
reh$subtype[colnames(reh) %in% gate("multi_131") ] <- "KOC"
reh$subtype[as.character(reh$seurat_clusters) %in% c( "11") & reh$age == "pcw11"] <- "MPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("17")] <- "MC"
reh$subtype[as.character(reh$seurat_clusters) %in% c("17") & reh$age == "pcw11"] <- "RPC"
reh$subtype[as.character(reh$seurat_clusters) %in% c( "11") & reh$age == "pcw17" & colnames(reh) %in% gate("multi_135")] <- "MC"
reh$subtype[colnames(reh) %in% gate("multi_136") ] <- "MC"
reh$subtype[reh$subtype == "11"] <- "MPC"
reh$subtype[reh$subtype == "7"] <- "RMC1"
reh$subtype[reh$subtype %in% c("6", "22", "23")] <- "RMC2"
reh$subtype[reh$subtype == "8" & reh$age == "pcw11"] <- "HC"
reh$subtype[colnames(reh) %in% gate("multi_141") ] <- "RMC2"

saveRDS(reh, "results/reh_multiome.rds")
for (s in stages) {
  ref <- subset(reh, cells = colnames(reh)[reh$new_age == s])
  saveRDS(ref, file.path("results", paste0(s, "_reference.rds")))
}
