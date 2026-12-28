call_peaks <- function(proj) {
  proj <- addGroupCoverages(ArchRProj = proj, groupBy = field, force = TRUE)
  proj <- addReproduciblePeakSet(ArchRProj = proj, groupBy = field, peakMethod = "Tiles",
                                 cutOff = 0.05, force = TRUE)
  addPeakMatrix(proj)
}
