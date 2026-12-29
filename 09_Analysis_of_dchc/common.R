library(Seurat)
library(Signac)

stages <- c("11" = "10-11 PCW", "14" = "14 PCW", "16" = "16-17 PCW")
types <- c("Lateral_Pro", "OPC", "DC", "OHC", "intermediate_OHC",
           "Medial_Pro", "IPhC_IBC", "IPC", "IHC", "intermediate_IHC")
out <- "results"
root <- file.path(out, "multiVI")
for (p in c(root, "results/review", "results/figures", "results/markers")) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

load_final <- function(motifs = FALSE) {
  path <- if (motifs) "results/dchc_chromvar.rds" else "results/dchc_all.rds"
  x <- readRDS(path)
  stopifnot(all(x$newtype_final %in% types))
  DefaultAssay(x) <- "RNA"
  Idents(x) <- "newtype_final"
  x
}

# Read cell-indexed tables by barcode, never by row position.
align_table <- function(path, ids) {
  d <- read.csv(path, check.names = FALSE, colClasses = "character", na.strings = "")
  if (anyDuplicated(d$barcode) || !setequal(ids, d$barcode)) stop("Check barcodes in ", path)
  d[match(ids, d$barcode), , drop = FALSE]
}
