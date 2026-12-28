# CellOracle | Estimate peak coaccessibility for the cell set used in GRN training.
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Signac))
suppressPackageStartupMessages(library(cicero))
# Supply the Seurat RDS, Oracle cell metadata CSV, and genome FASTA index.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Expected: Seurat RDS, metadata CSV, genome .fai")
set.seed(123)
dir.create("cicero", showWarnings = FALSE)
dir.create("qc", showWarnings = FALSE)
x <- readRDS(args[1])
rna_cells <- rownames(read.csv(args[2], row.names = 1, check.names = FALSE))
stopifnot(all(rna_cells %in% colnames(x)))
x <- subset(x, cells = rna_cells)
counts <- GetAssayData(x, assay = "ATAC", slot = "counts")[, rna_cells]
gr <- granges(x[["ATAC"]])
stopifnot(length(gr) == nrow(counts))
ref <- args[3]
chroms <- read.delim(ref, header = FALSE)[, 1:2]
chroms <- chroms[chroms$V1 %in% paste0("chr", c(1:22, "X", "Y")), ]
# GRanges is 1-based closed; motif/BED coordinates are 0-based half-open.
peaks <- data.frame(chr = as.character(seqnames(gr)), bp1 = BiocGenerics::start(gr) - 1L, bp2 = BiocGenerics::end(gr))
valid <- peaks$chr %in% chroms$V1 & peaks$bp1 >= 0L &
  peaks$bp2 <= chroms$V2[match(peaks$chr, chroms$V1)] & Matrix::rowSums(counts > 0) >= 10
valid[is.na(valid)] <- FALSE
write.csv(data.frame(original_peak = rownames(counts), peaks, retained = valid),
          "qc/peak_filter.csv", row.names = FALSE)
counts <- counts[valid, ]
peaks <- peaks[valid, ]
peaks$site_name <- paste(peaks$chr, peaks$bp1, peaks$bp2, sep = "_")
rownames(peaks) <- rownames(counts) <- peaks$site_name
stopifnot(!anyDuplicated(peaks$site_name), all(Matrix::colSums(counts) > 0))
counts@x[] <- 1
cells <- data.frame(cells = colnames(counts), row.names = colnames(counts))
cds <- monocle::newCellDataSet(counts,
  phenoData = methods::new("AnnotatedDataFrame", data = cells),
  featureData = methods::new("AnnotatedDataFrame", data = peaks),
  expressionFamily = VGAM::binomialff(), lowerDetectionLimit = 0)
cds@expressionFamily@vfamily <- "binomialff"
# ATAC-only LSI, excluding component 1; WNN UMAP remains for perturbation plots.
coords <- Embeddings(x, "lsi")[colnames(counts), 2:30, drop = FALSE]
stopifnot(all(is.finite(coords)), identical(rownames(coords), colnames(counts)))
rm(x, counts); gc()
aggregated <- make_cicero_cds(cds, reduced_coordinates = coords, k = 50)
saveRDS(aggregated, "cicero/aggregated_cds.rds")
write.csv(data.frame(x = rownames(cds)), "cicero/all_peaks.csv")
connections <- run_cicero(aggregated, chroms)
stopifnot(nrow(connections) > 0)
write.csv(connections, "cicero/cicero_connections.csv")
writeLines(capture.output(sessionInfo()), "qc/cicero_session.txt")
