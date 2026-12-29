# RNA PCA and ATAC latent semantic indexing for individual batches.
reduce_batch <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 50)
  DefaultAssay(obj) <- "ATAC"
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj)
  RunSVD(obj, n = 50)
}

# Within-age integration uses 40 dimensions. The cross-age merge uses 30.
integrate_wnn <- function(objects, across_ages = FALSE) {
  if (length(objects) < 2) stop("Integration requires at least two objects.")
  if (!across_ages) objects <- lapply(objects, reduce_batch)
  obj <- merge(objects[[1]], y = unname(objects[-1]), project = "multiome")

  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 50)
  obj <- harmony::RunHarmony(obj, group.by.vars = "batch", reduction.use = "pca")

  DefaultAssay(obj) <- "ATAC"
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj)
  obj <- RunSVD(obj, n = 50)
  corrected <- harmony::HarmonyMatrix(
    data_mat = Embeddings(obj, "lsi"), meta_data = obj[[]], vars_use = "batch"
  )
  obj[["harmony.lsi"]] <- CreateDimReducObject(
    embeddings = corrected, key = "harmonyLSI_", assay = "ATAC"
  )
  last <- if (across_ages) 30 else 40
  obj <- FindMultiModalNeighbors(
    obj, reduction.list = list("harmony", "harmony.lsi"),
    dims.list = list(1:last, 2:last)
  )
  RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap")
}
