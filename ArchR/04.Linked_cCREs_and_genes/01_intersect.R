# Retain the ArchR indices and metadata needed by plotPeak2GeneHeatmap.
intersect_links <- function(proj) {
  links <- getPeak2GeneLinks(ArchRProj = proj, corCutOff = 0.25, resolution = 1000,
                             returnLoops = FALSE)
  if (!nrow(links)) stop("No P2G links passed the ArchR filters.")
  peaks <- getPeakSet(proj)
  ids <- peak_ids(S4Vectors::metadata(links)$peakSet)[links$idxATAC]
  genes <- S4Vectors::metadata(links)$geneSet$name[links$idxRNA]
  stopifnot(length(genes) == length(ids), !anyNA(ids), !anyNA(genes))
  cpm <- readRDS(file.path(out, "filtered_cpm.rds"))
  keep <- ids %in% rownames(cpm)
  if (!any(keep)) stop("No supported cCRE overlaps the P2G table.")
  links <- links[keep, , drop = FALSE]
  tab <- as.data.frame(links)
  tab$peak_id <- ids[keep]
  tab$gene <- genes[keep]
  saveRDS(links, file.path(out, "linked_pairs.rds"))
  write.csv(tab, file.path(out, "linked_pairs.csv"), row.names = FALSE)
  subset_ids <- unique(tab$peak_id)
  key <- peak_ids(peaks)
  atac <- order_peaks(cpm[subset_ids, , drop = FALSE], setNames(as.character(peaks$peakType), key))
  # The source enrichment uses the peak caller's Group, distinct from the Z-score maximum.
  if (is.null(peaks$Group)) stop("ArchR peak Group is required for motif enrichment.")
  atac$annotation$Group <- as.character(peaks$Group)[match(atac$annotation$peak_id, key)]
  saveRDS(atac, file.path(out, "linked_ccres.rds"))
  write.csv(atac$annotation, file.path(out, "linked_ccres.csv"), row.names = FALSE)
}
