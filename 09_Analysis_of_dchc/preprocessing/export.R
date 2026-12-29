# The parent object already supplies a common gene and peak space.
export_run <- function(x, ids, run) {
  dest <- file.path(root, run)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  rna <- LayerData(x, assay = "RNA", layer = "counts")[, ids, drop = FALSE]
  atac <- LayerData(x, assay = "ATAC", layer = "counts")[, ids, drop = FALSE]
  if (run == "dc_11") {
    atac <- atac[Matrix::rowSums(atac > 0) >= 10, , drop = FALSE]
  }
  stopifnot(identical(colnames(rna), ids), identical(colnames(atac), ids),
            !anyDuplicated(ids), nrow(atac) > 0)
  meta <- x[[]][ids, , drop = FALSE]
  fields <- c("batch", "age", "stage", "lineage", "subtype_merge", "newtype")
  meta <- meta[, intersect(fields, names(meta)), drop = FALSE]
  write.csv(data.frame(barcode = ids, meta), file.path(dest, "cell_metadata.csv"), row.names = FALSE)
  Matrix::writeMM(rna, file.path(dest, "rna_counts.mtx"))
  Matrix::writeMM(atac, file.path(dest, "atac_counts.mtx"))
  writeLines(ids, file.path(dest, "barcodes.tsv"))
  writeLines(rownames(rna), file.path(dest, "genes.tsv"))
  writeLines(rownames(atac), file.path(dest, "peaks.tsv"))
}

export_round <- function(x, phase) {
  runs <- switch(phase,
    lineage = paste(x$lineage, x$stage, sep = "_"),
    stage = paste0("dchc_", x$stage),
    all = rep("dchc_all", ncol(x)))
  for (run in unique(runs)) export_run(x, colnames(x)[runs == run], run)
  writeLines(sort(unique(runs)), file.path(root, paste0(phase, ".txt")))
  saveRDS(x, file.path(out, paste0(phase, "_input.rds")))
}
