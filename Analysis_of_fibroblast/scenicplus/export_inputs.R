# Mesenchymal analysis | Keep cell identifiers aligned across expression, accessibility and metadata exports.
library(Seurat)
library(Signac)
library(Matrix)
library(GenomicRanges)

project <- Sys.getenv("MESENCHYMAL_WORKDIR")
root <- file.path(project, "scenic")
shared <- file.path(root, "shared")

dir.create(shared, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------
# Export SCENIC+ inputs
# Align RNA, ATAC and metadata by cell
# Match BED rows to ATAC features
# --------------------------------------------------
export_inputs <- function(rna, atac, peaks, meta, out) {
  
  stopifnot(
    identical(colnames(rna), colnames(atac)),
    identical(colnames(rna), rownames(meta)),
    nrow(atac) == length(peaks),
    all(Matrix::colSums(rna) > 0),
    all(Matrix::colSums(atac) > 0)
  )
  
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  
  # Remove all-zero genes and peaks
  keep_genes <- Matrix::rowSums(rna) > 0
  keep_peaks <- Matrix::rowSums(atac > 0L) > 0
  
  rna_use <- rna[keep_genes, , drop = FALSE]
  atac_use <- atac[keep_peaks, , drop = FALSE]
  peaks_use <- peaks[keep_peaks]
  
  cell_data <- data.frame(
    cell_id = colnames(rna_use),
    meta[, c("age", "sample", "subtype"), drop = FALSE],
    row.names = NULL
  )
  
  # Save Matrix Market row and column labels separately
  Matrix::writeMM(rna_use, file.path(out, "rna.mtx"))
  Matrix::writeMM(atac_use, file.path(out, "atac.mtx"))
  
  writeLines(
    rownames(rna_use),
    file.path(out, "genes.tsv")
  )
  
  write.table(
    cell_data,
    file.path(out, "cells.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Convert GRanges to BED coordinates
  rtracklayer::export(
    peaks_use,
    con = file.path(out, "peaks.bed"),
    format = "BED"
  )
  
  message(
    basename(out),
    " cells ", ncol(rna_use),
    ", genes ", nrow(rna_use),
    ", peaks ", nrow(atac_use)
  )
}

# --------------------------------------------------
# Export each age separately
# Retain raw counts for merging
# --------------------------------------------------
rna_list <- list()
atac_list <- list()
meta_list <- list()

reference_peaks <- NULL
reference_peak_names <- NULL
reference_genes <- NULL

for (w in c(11, 14, 16)) {
  
  age_name <- paste0("pcw", w)
  message("Processing ", age_name)
  
  sn <- readRDS(
    file.path(project, "data", paste0("mesenchymal_", w, ".rds"))
  )
  
  rna <- GetAssayData(sn, assay = "RNA", layer = "counts")
  atac <- GetAssayData(sn, assay = "ATAC", layer = "counts")
  peaks <- GenomicRanges::granges(sn[["ATAC"]])
  
  stopifnot(
    identical(colnames(rna), colnames(atac)),
    nrow(atac) == length(peaks),
    anyDuplicated(colnames(rna)) == 0L
  )
  
  meta <- sn[[]][
    colnames(rna),
    c("age", "sample", "subtype"),
    drop = FALSE
  ]
  
  if (is.null(reference_peaks)) {
    
    reference_peaks <- peaks
    reference_peak_names <- rownames(atac)
    reference_genes <- rownames(rna)
    
    # Use shared peak coordinates for the motif database
    rtracklayer::export(
      reference_peaks,
      con = file.path(shared, "common_peaks.bed"),
      format = "BED"
    )
    
  } else {
    
    # Align features before combining columns
    stopifnot(
      identical(rownames(rna), reference_genes),
      identical(rownames(atac), reference_peak_names),
      identical(
        as.character(seqnames(peaks)),
        as.character(seqnames(reference_peaks))
      ),
      identical(start(peaks), start(reference_peaks)),
      identical(end(peaks), end(reference_peaks))
    )
  }
  
  export_inputs(
    rna = rna,
    atac = atac,
    peaks = peaks,
    meta = meta,
    out = file.path(root, age_name)
  )
  
  rna_list[[age_name]] <- rna
  atac_list[[age_name]] <- atac
  meta_list[[age_name]] <- meta
  
  rm(sn, rna, atac, peaks, meta)
  gc()
}

# --------------------------------------------------
# Merge paired cells across ages
# --------------------------------------------------
all_cells <- unlist(
  lapply(rna_list, colnames),
  use.names = FALSE
)

# Require unique cell names across ages
stopifnot(anyDuplicated(all_cells) == 0L)

rna_combined <- do.call(cbind, unname(rna_list))
atac_combined <- do.call(cbind, unname(atac_list))
meta_combined <- do.call(rbind, unname(meta_list))

stopifnot(
  identical(colnames(rna_combined), all_cells),
  identical(colnames(atac_combined), all_cells),
  identical(rownames(meta_combined), all_cells)
)

# Drop peaks with zero counts after merging
# Keep peaks detected at any age
export_inputs(
  rna = rna_combined,
  atac = atac_combined,
  peaks = reference_peaks,
  meta = meta_combined,
  out = file.path(root, "combined")
)
