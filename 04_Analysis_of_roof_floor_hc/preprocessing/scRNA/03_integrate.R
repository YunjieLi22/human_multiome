library(Seurat)
library(Signac)
library(harmony)
source("common.R")

# Prefer the reviewed 16 PCW object when available.
scRNA_list <- lapply(c("results/sc11.rds", "results/sc14.rds",
                       if (file.exists("data/sc/reh_16_scRNA_filter.rds"))
                         "data/sc/reh_16_scRNA_filter.rds" else "results/sc16.rds"), readRDS)
scRNA_list <- lapply(scRNA_list, function(x) {
  DefaultAssay(x) <- "RNA"
  x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000)
  FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
anchors <- FindIntegrationAnchors(
  object.list = scRNA_list,
  dims = 1:30,
  anchor.features = 2000
)

reh_scRNA <- IntegrateData(
  anchorset = anchors,
  dims = 1:30
)

DefaultAssay(reh_scRNA) <- "integrated"
reh_scRNA <- ScaleData(reh_scRNA, features = rownames(reh_scRNA))
reh_scRNA <- RunPCA(reh_scRNA, features = VariableFeatures(reh_scRNA))
reh_scRNA <- FindNeighbors(reh_scRNA, dims = 1:20)

reh_scRNA <- RunHarmony(
  reh_scRNA,
  group.by.vars = "batch",
  reduction.use = "pca"
)
reh_scRNA <- RunUMAP(reh_scRNA, dims = 1:20, reduction = "harmony", reduction.name = "harmony.umap")

DefaultAssay(reh_scRNA) <- "RNA"
reh_scRNA <- JoinLayers(reh_scRNA)
reh_scRNA$subtype_final <- as.character(reh_scRNA$subtype_new)
saveRDS(reh_scRNA, "results/sc_before_gates.rds")
reh_scRNA$subtype_final[colnames(reh_scRNA) %in% gate("sc_476")] <- "FPC"

reh_scRNA$test <- reh_scRNA$subtype_final
reh_scRNA$test[colnames(reh_scRNA) %in% gate("sc_479")] <- "test"

cells1 <- colnames(reh_scRNA)[reh_scRNA$test == "test" & reh_scRNA$subtype_final != "HC" ]
cells2 <- colnames(reh_scRNA)[colnames(reh_scRNA) %in% gate("sc_483") & reh_scRNA$subtype_final != "HC" ]

reh_scRNA <- subset(reh_scRNA, cells = setdiff(Cells(reh_scRNA), cells1))
reh_scRNA <- subset(reh_scRNA, cells = setdiff(Cells(reh_scRNA), cells2))

saveRDS(reh_scRNA, "results/reh_scRNA.rds")
