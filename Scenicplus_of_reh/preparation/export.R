# Export the four paired Seurat objects from 05_SCENIC+.R.
library(Seurat)
library(Signac)
library(SingleCellExperiment)
library(zellkonverter)
library(rtracklayer)

export_reh <- function(obj, dataset, root = "work") {
  cfg <- jsonlite::read_json("config/datasets.json")[[dataset]]
  if (is.null(cfg)) stop("Unknown dataset.")
  path <- file.path(root, dataset)
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  fields <- c("orig.ident", "batch", "age", "new_age")
  fields <- switch(dataset,
    all = c("subtype", fields, "maintype_final"),
    "10_11" = c(fields, "maintype_final", "subtype_merge"),
    c("subtype_final", fields, "maintype_new", "subtype_merge")
  )
  meta <- obj[[]][, fields, drop = FALSE]
  meta[] <- lapply(meta, as.character)
  for (assay in c("RNA", "ATAC")) {
    counts <- GetAssayData(obj, assay = assay, layer = "counts")
    if (!setequal(colnames(counts), rownames(meta))) stop("Unpaired RNA and ATAC cells.")
    sce <- SingleCellExperiment(assays = list(counts = counts[, rownames(meta), drop = FALSE]),
                                colData = meta)
    writeH5AD(sce, file.path(path, paste0(cfg$prefix, "_", assay, ".h5ad")), X_name = "counts")
  }
  peaks <- StringToGRanges(rownames(obj[["ATAC"]]), sep = c(":", "-"))
  if (dataset == "all") {
    peaks <- peaks[as.character(seqnames(peaks)) %in% paste0("chr", c(1:22, "X", "Y"))]
  }
  prefix <- if (dataset == "all") "reh" else paste0("reh_", dataset)
  export.bed(peaks, file.path(path, paste0(prefix, "_consensus_regions.bed")))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2) stop("Usage: Rscript preparation/export.R DATASET INPUT.rds")
  export_reh(readRDS(args[2]), args[1])
}
