# Use a local copy so the full project retains its original link table.
plot_1F <- function(proj, filtered = TRUE) {
  if (filtered) {
    S4Vectors::metadata(proj@peakSet)$Peak2GeneLinks <- readRDS(file.path(out, "linked_pairs.rds"))
  }
  panel_pdf(if (filtered) "1F" else "1F_original", 25, 15, {
    args <- list(ArchRProj = proj, groupBy = "maintype_ordered", palGroup = colors_ct,
                 nPlot = 40000)
    if (filtered) args$corCutOff <- 0.25
    draw(do.call(ArchR::plotPeak2GeneHeatmap, args))
  })
}
