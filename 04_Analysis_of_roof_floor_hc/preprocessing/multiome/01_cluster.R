library(Seurat)
library(Signac)
library(harmony)
source("common.R")

pbmc_integrated <- readRDS("data/multiome/pbmc_integrated.rds")
reh <- subset(pbmc_integrated, cells = colnames(pbmc_integrated)[pbmc_integrated$maintype_final %in% c("Roof_cell", "Floor_cell", "Hair_cell")])

# Process RNA and chromatin accessibility separately.
DefaultAssay(reh) <- "RNA"
reh <- JoinLayers(reh)

reh <- NormalizeData(reh)
reh <- FindVariableFeatures(reh)
reh <- ScaleData(reh)
reh <- RunPCA(reh, npcs = 50)

DefaultAssay(reh) <- "ATAC"

reh <- RunTFIDF(reh)
reh <- FindTopFeatures(reh)
reh <- RunSVD(reh, n = 50)

# Correct each modality for batch and construct the WNN graph.
DefaultAssay(reh) <- "RNA"
reh <- harmony::RunHarmony(
  reh,
  group.by.vars = "batch",
  reduction.use = "pca"
)

lsi_embed <- Embeddings(reh, "lsi")
harmony_embed <- HarmonyMatrix(
  data_mat = lsi_embed,
  meta_data = reh@meta.data,
  vars_use = "batch"
)
reh[["harmony.lsi"]] <- CreateDimReducObject(
  embeddings = harmony_embed,
  key = 'harmonylsi_',
  assay = "ATAC"
)

reh <- FindMultiModalNeighbors(
  object = reh,
  reduction.list = list("harmony", "harmony.lsi"),
  dims.list = list(1:40, 2:40)
)

reh <- RunUMAP(
  reh,
  nn.name = "weighted.nn", reduction.name = "wnn.umap"
)

reh <- FindClusters(
  reh,
  graph.name = "wsnn",
  resolution = 0.5
)

DefaultAssay(reh) <- "RNA"
saveRDS(reh, "results/wnn.rds")
