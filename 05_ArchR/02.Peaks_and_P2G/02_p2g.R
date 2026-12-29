add_links <- function(proj) {
  proj <- addCoAccessibility(ArchRProj = proj, reducedDims = "IterativeLSI")
  loops <- getCoAccessibility(proj, corCutOff = 0.5, resolution = 1000, returnLoops = TRUE)
  saveRDS(loops, file.path(out, "coaccessibility.rds"))
  obj <- readRDS(file.path(input, object_file))
  DefaultAssay(obj) <- "RNA"
  if (dataset == "maintype")
    obj <- Seurat::DietSeurat(obj, assays = "RNA", dimreducs = NULL, graphs = NULL)
  proj <- addGeneIntegrationMatrix(
    ArchRProj = proj, useMatrix = "GeneScoreMatrix", matrixName = "GeneIntegrationMatrix",
    reducedDims = "IterativeLSI", seRNA = obj, addToArrow = TRUE, groupRNA = label,
    nameCell = "predictedCell", nameGroup = "predictedGroup", nameScore = "predictedScore",
    force = TRUE, verbose = TRUE
  )
  addPeak2GeneLinks(ArchRProj = proj, reducedDims = "IterativeLSI")
}
