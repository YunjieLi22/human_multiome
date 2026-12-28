annotate_motifs <- function(proj) {
  proj <- addBgdPeaks(proj, force = TRUE)
  proj <- addMotifAnnotations(ArchRProj = proj, motifSet = "cisbp",
                              annoName = "Motif_cisbp", force = TRUE)
  addDeviationsMatrix(ArchRProj = proj, peakAnnotation = "Motif_cisbp",
                      matrixName = "MotifCisBP", force = TRUE)
}

# Optional deviation matrices from the source, separate from the CIS-BP enrichment.
add_jaspar <- function(proj) {
  key <- paste0("Motif_", jaspar)
  proj <- addMotifAnnotations(ArchRProj = proj, motifSet = jaspar, annoName = key)
  addDeviationsMatrix(ArchRProj = proj, peakAnnotation = key,
                      matrixName = sub("JASPAR", "MotifJASOAR", jaspar))
}
