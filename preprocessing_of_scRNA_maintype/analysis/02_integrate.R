# Use the same anchor, PCA and clustering settings at both integration stages.
integrate_clusters <- function(objects) {
  anchors <- FindIntegrationAnchors(object.list = objects, dims = 1:30,
                                    anchor.features = 2000)
  obj <- IntegrateData(anchorset = anchors, dims = 1:30)
  obj <- ScaleData(obj, features = rownames(obj))
  obj <- RunPCA(obj, features = VariableFeatures(obj))
  obj <- FindNeighbors(obj, dims = 1:20)
  FindClusters(obj, resolution = 0.25)
}

integrate_age <- function(objects) {
  RunUMAP(integrate_clusters(objects), dims = 1:20)
}
