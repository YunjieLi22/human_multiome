# Map organoid RNA to the fetal epithelial reference used in Figure S4G.
map_organoids <- function(query, reference) {
  if (!"batch" %in% names(query[[]])) query$batch <- as.character(query$orig.ident)
  keep <- colnames(query)[query$batch %in% c("con", "NFIB")]
  if (length(keep) < ncol(query)) query <- subset(query, cells = keep)
  stopifnot(setequal(as.character(query$batch), c("con", "NFIB")),
            "subtype_merge" %in% names(reference[[]]))
  query$dataset <- "organoid"
  reference$dataset <- "tissue"
  DefaultAssay(query) <- "RNA"
  DefaultAssay(reference) <- "RNA"
  if (inherits(query[["RNA"]], "Assay5")) query <- JoinLayers(query, assay = "RNA")
  if (inherits(reference[["RNA"]], "Assay5")) reference <- JoinLayers(reference, assay = "RNA")
  features <- intersect(VariableFeatures(reference), rownames(query))
  if (!length(features)) stop("Check reference RNA variable features and query gene names.")
  query <- NormalizeData(query, normalization.method = "LogNormalize", scale.factor = 10000)
  query <- ScaleData(query, features = features)
  anchors <- FindTransferAnchors(
    reference = reference, query = query, normalization.method = "LogNormalize",
    reference.reduction = "pca", features = features, dims = 1:20
  )
  reference <- RunUMAP(reference, dims = 1:20, reduction = "harmony",
                       reduction.name = "harmony.umap", return.model = TRUE)
  query <- MapQuery(anchorset = anchors, query = query, reference = reference,
                    refdata = list(celltype = "subtype_merge"),
                    reference.reduction = "pca", reduction.model = "harmony.umap")
  # Complete the metadata fields used for the expression analysis.
  query$group <- as.character(query$batch)
  query$batch_celltype <- paste(query$group, query$predicted.celltype, sep = "_")
  list(query = query, reference_xy = Embeddings(reference, "harmony.umap")[, 1:2, drop = FALSE])
}
