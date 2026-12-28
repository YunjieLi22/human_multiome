peak_ids <- function(gr) paste0(as.character(seqnames(gr)), ":", start(gr), "-", end(gr))

pseudobulk <- function(counts, type, sample_id, levels_ct) {
  stopifnot(length(type) == ncol(counts), length(sample_id) == ncol(counts),
            !anyNA(sample_id), all(type %in% levels_ct))
  means <- support <- matrix(0, nrow(counts), length(levels_ct),
                             dimnames = list(rownames(counts), levels_ct))
  valid <- setNames(integer(length(levels_ct)), levels_ct)
  for (ct in levels_ct) {
    for (id in unique(sample_id)) {
      idx <- which(type == ct & sample_id == id)
      if (length(idx) < 10) next
      x <- Matrix::rowSums(counts[, idx, drop = FALSE])
      if (sum(x) == 0) next
      cpm <- x / sum(x) * 1e6
      means[, ct] <- means[, ct] + cpm
      support[, ct] <- support[, ct] + (cpm > 4)
      valid[ct] <- valid[ct] + 1L
    }
    if (valid[ct]) means[, ct] <- means[, ct] / valid[ct]
  }
  if (any(!valid)) warning("Zero valid pseudobulks in ", paste(names(valid)[!valid], collapse = ", "))
  list(cpm = means, support = support, valid = valid)
}

run_bulk <- function(proj) {
  se <- getMatrixFromProject(proj, useMatrix = "PeakMatrix")
  counts <- assay(se)
  rownames(counts) <- peak_ids(rowRanges(se))
  meta <- as.data.frame(getCellColData(proj))[colnames(counts), , drop = FALSE]
  stopifnot(identical(rownames(meta), colnames(counts)))
  x <- pseudobulk(counts, as.character(meta[[field]]), as.character(meta[[replicate_field]]), groups)
  peaks <- getPeakSet(proj)
  x$peak_type <- setNames(as.character(peaks$peakType), peak_ids(peaks))
  stopifnot(length(x$peak_type) > 0, all(rownames(counts) %in% names(x$peak_type)))
  saveRDS(x, file.path(out, "pseudobulk.rds"))
}
