# Apply reviewed cluster identities or use the prepared per-cell labels.
annotate_organoids <- function(obj, mapping = NULL) {
  if (!is.null(mapping)) {
    map <- read.delim(mapping, colClasses = "character")
    stopifnot(all(c("cluster", "celltype") %in% names(map)), !anyDuplicated(map$cluster))
    obj$celltype <- map$celltype[match(as.character(obj$seurat_clusters), map$cluster)]
  }
  stopifnot(all(c("condition", "celltype") %in% names(obj[[]])),
            setequal(as.character(obj$condition), conditions),
            setequal(as.character(obj$celltype), cell_types))
  DefaultAssay(obj) <- "RNA"
  if (inherits(obj[["RNA"]], "Assay5")) obj <- JoinLayers(obj, assay = "RNA")
  if (!"data" %in% Layers(obj[["RNA"]])) {
    obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  }
  obj
}

umap_table <- function(obj) {
  xy <- Embeddings(obj, "umap")
  markers <- c("MYO7A", "MYO15A")
  expr <- LayerData(obj, assay = "RNA", layer = "data")
  stopifnot(all(markers %in% rownames(expr)), setequal(rownames(xy), colnames(obj)))
  meta <- obj[[]][rownames(xy), ]
  data.frame(x = xy[, 1], y = xy[, 2], condition = factor(meta$condition, conditions),
             celltype = factor(meta$celltype, cell_types),
             t(as.matrix(expr[markers, rownames(xy), drop = FALSE])))
}
