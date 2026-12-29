# Integrate the two QC-filtered libraries using the source SCT parameters.
integrate_organoids <- function(objects) {
  stopifnot(identical(names(objects), c("con", "NFIB")))
  objects <- lapply(objects, SCTransform, vars.to.regress = "percent.mt",
                    vst.flavor = "v2", variable.features.n = 3000, verbose = FALSE)
  features <- SelectIntegrationFeatures(object.list = objects, nfeatures = 3000)
  objects <- PrepSCTIntegration(object.list = objects, anchor.features = features)
  anchors <- FindIntegrationAnchors(object.list = objects, normalization.method = "SCT",
                                    anchor.features = features)
  obj <- IntegrateData(anchorset = anchors, normalization.method = "SCT")
  obj <- RunPCA(obj, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:30)
  obj <- FindClusters(obj, resolution = 0.5)
  RunUMAP(obj, dims = 1:30)
}
