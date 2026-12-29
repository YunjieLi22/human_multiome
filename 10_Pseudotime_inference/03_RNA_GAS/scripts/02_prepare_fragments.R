# Hair cell pseudotime | Index filtered fragments and associate sample-specific files with Seurat barcodes.
prepare_fragments <- function(cells) {
  qc <- read.csv("qc/fragment_validation.csv", stringsAsFactors = FALSE)
  sample_cells <- split(cells, sub("#.*", "", cells))
  stopifnot(length(sample_cells) == 19L, setequal(qc$sample, names(sample_cells)),
    all(qc$expected_cells == qc$matched_cells), sum(qc$matched_cells) == length(cells))
  indexed <- parallel::mclapply(names(sample_cells), function(sample) {
    source <- file.path(".work/fragments", paste0(sample, ".tsv"))
    compressed <- paste0(source, ".gz")
    if (!file.exists(compressed) || !file.exists(paste0(compressed, ".tbi")) ||
        (file.exists(source) && file.mtime(source) >= file.mtime(compressed))) {
      temporary <- sub("\\.gz$", ".new.gz", compressed)
      Rsamtools::bgzip(source, dest = temporary, overwrite = TRUE)
      index <- Rsamtools::indexTabix(temporary, format = "bed")
      stopifnot(file.rename(temporary, compressed), file.rename(index, paste0(compressed, ".tbi")))
    }
    barcodes <- sample_cells[[sample]]
    Signac::CreateFragmentObject(path = normalizePath(compressed),
      cells = setNames(barcodes, barcodes), validate.fragments = FALSE, verbose = FALSE)
  }, mc.cores = 5L, mc.preschedule = FALSE)
  if (any(vapply(indexed, inherits, logical(1), "try-error"))) {
    stop(paste("Fragment indexing failed", paste(indexed[vapply(indexed, inherits, logical(1), "try-error")], collapse = "\n")))
  }
  indexed
}
