library(Seurat)
library(Signac)
library(harmony)
source("common.R")

reh_scRNA <- readRDS("results/reh_scRNA.rds")
reh <- readRDS("results/reh_multiome.rds")
for (x in list(reh, reh_scRNA)) stopifnot("batch" %in% names(x[[]]))
reh$tag <- "snMultiome-seq"
reh_scRNA$tag <- "scRNA-seq"
reh$major <- as.character(reh$maintype_final)
reh_scRNA$major <- as.character(reh_scRNA$maintype_new)
reh_scRNA$new_age <- stage(if ("new_age" %in% names(reh_scRNA[[]])) reh_scRNA$new_age else reh_scRNA$age)
reh$source_cell <- colnames(reh)
reh_scRNA$source_cell <- colnames(reh_scRNA)
DefaultAssay(reh) <- "RNA"
DefaultAssay(reh_scRNA) <- "RNA"
reh$subtype_final <- reh$subtype

Idents(reh) <- reh$subtype_final
Idents(reh_scRNA) <- reh_scRNA$subtype_final

anchors <- FindIntegrationAnchors(
  object.list = list(reh_scRNA, reh),
  dims = 1:30,
  anchor.features = 2000
)

reh_merge <- IntegrateData(
  anchorset = anchors,
  dims = 1:30
)

DefaultAssay(reh_merge) <- "integrated"
reh_merge <- ScaleData(reh_merge, features = rownames(reh_merge))
reh_merge <- RunPCA(reh_merge, features = VariableFeatures(reh_merge))
reh_merge <- FindNeighbors(reh_merge, dims = 1:20)

reh_merge<- RunHarmony(
  reh_merge,
  group.by.vars = "batch",
  reduction.use = "pca"
)
reh_merge <- RunUMAP(reh_merge, dims = 1:20, reduction = "harmony", reduction.name = "harmony.umap")

reh_merge$tag_batch <- paste0(reh_merge$tag, "_", reh_merge$orig.ident)
reh_merge$tag_age <- paste0(reh_merge$tag, "_", reh_merge$new_age)

reh_merge$subtype_merge <- as.character(reh_merge$subtype_final)

saveRDS(reh_merge, "results/joint_before_gates.rds")
# Preserve each reviewed selection separately.
cells6 <- gate("joint_cells6")
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_65")] <- "SDC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_66")] <- "OSC/HeC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_67")] <- "Mitotic FPC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_68")] <- "ISC/IDC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_69") & reh_merge$subtype_merge == "HC"] <- "FPC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_70") & reh_merge$subtype_merge == "HC"] <- "SDC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_71") & reh_merge$subtype_merge == "HC"] <- "OSC/HeC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_72") & reh_merge$subtype_merge == "HC"] <- "RC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_73") & reh_merge$subtype_merge == "HC"] <- "Mitotic FPC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_74") & reh_merge$subtype_merge == "HC"] <- "KOC"
reh_merge$subtype_merge[colnames(reh_merge) %in% gate("joint_75") & colnames(reh_merge) %in% cells6] <- "MSDC"

DefaultAssay(reh_merge) <- "RNA"
reh_merge <- JoinLayers(reh_merge)
Idents(reh_merge) <- "subtype_merge"
saveRDS(reh_merge, "results/reh_merge.rds")
# Transfer final labels back by original barcode, even if Seurat renamed cells.
m <- reh_merge[[]]
m <- m[m$tag == "snMultiome-seq", ]
stopifnot(setequal(m$source_cell, colnames(reh)), !anyDuplicated(m$source_cell))
reh$subtype_merge <- as.character(m$subtype_merge[match(colnames(reh), m$source_cell)])
saveRDS(reh, "results/reh_multiome_final.rds")
