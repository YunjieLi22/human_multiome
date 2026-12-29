library(Seurat)
library(Signac)
source("common.R")

map_stage <- function(age, ref_stage) {
  x <- readRDS(sprintf("data/sc/scRNA_%s.rds", age))
  cells <- colnames(x)[x$maintype_new %in% c("Roof_cell", "Floor_cell", "Hair_cell")]
  x <- subset(x, cells = cells)
  DefaultAssay(x) <- "RNA"
  if (age == 16) {
    for (layer in c("data.3", "scale.data.3", "counts.3")) {
      if (layer %in% Layers(x[["RNA"]])) LayerData(x[["RNA"]], layer = layer) <- NULL
    }
  }
  x <- JoinLayers(x)
  x[["RNA"]] <- split(x[["RNA"]], f = x$batch)
  x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  x <- ScaleData(x, features = VariableFeatures(x))
  x <- RunPCA(x, features = VariableFeatures(x))
  x <- IntegrateLayers(x, method = CCAIntegration, orig.reduction = "pca",
                       new.reduction = "integrated.cca")
  x <- FindNeighbors(x, reduction = "integrated.cca", dims = 1:20)
  x <- FindClusters(x, resolution = 0.5)
  x <- RunUMAP(x, reduction = "integrated.cca", reduction.name = "umap.cca", dims = 1:20)
  x <- JoinLayers(x)
  ref <- readRDS(sprintf("results/%s_reference.rds", ref_stage))
  DefaultAssay(ref) <- "RNA"
  anchors <- FindTransferAnchors(reference = ref, query = x,
                                 normalization.method = "LogNormalize",
                                 reference.reduction = "harmony", dims = 1:50)
  x <- MapQuery(anchorset = anchors, query = x, reference = ref,
                refdata = list(cluster = "subtype"), reference.reduction = "harmony")
  x$new_age <- ref_stage
  saveRDS(x, sprintf("results/sc%s_map.rds", age))
}
for (i in seq_along(stages)) map_stage(c(11, 14, 16)[i], stages[i])
