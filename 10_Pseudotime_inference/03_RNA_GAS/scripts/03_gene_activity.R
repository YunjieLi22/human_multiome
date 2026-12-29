# Hair cell pseudotime | Compute and normalize gene activity from fragments linked to the selected cells.
gene_annotation <- function(assay, reference) {
  annotation <- Annotation(assay)
  needed <- c("gene_biotype", "gene_name", "gene_id")
  source <- "stored assay annotation"
  if (!length(annotation) || !all(needed %in% colnames(S4Vectors::mcols(annotation)))) {
    annotation <- Signac::GetGRangesFromEnsDb(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
    source <- "EnsDb.Hsapiens.v86 (GRCh38)"
  }
  old_names <- GenomeInfoDb::seqlevels(annotation)
  bare <- !old_names %in% names(reference) & paste0("chr", old_names) %in% names(reference)
  new_names <- old_names
  new_names[bare] <- paste0("chr", old_names[bare])
  new_names[new_names == "MT" & "chrM" %in% names(reference)] <- "chrM"
  stopifnot(!anyDuplicated(new_names))
  GenomeInfoDb::seqlevels(annotation) <- new_names
  annotation <- annotation[as.character(seqnames(annotation)) %in% names(reference)]
  if (!length(annotation) || any(end(annotation) > reference[as.character(seqnames(annotation))])) {
    stop("Gene annotation coordinates incompatible with ARC GRCh38")
  }
  list(annotation = annotation, source = source)
}

compute_activity <- function(chromatin, cells, fragments, reference) {
  annotation <- gene_annotation(chromatin, reference)
  destination <- file.path("peaks", "gene_activity")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)

  message("Counting Signac gene activity for peaks")
  chromatin <- subset(chromatin, cells = cells)
  Fragments(chromatin) <- NULL
  Fragments(chromatin) <- fragments
  Annotation(chromatin) <- annotation$annotation
  activity_object <- CreateSeuratObject(counts = chromatin, assay = "peaks")
  activity <- Signac::GeneActivity(activity_object, assay = "peaks", extend.upstream = 2000,
    extend.downstream = 0, biotypes = "protein_coding", max.width = 500000)
  if (anyDuplicated(rownames(activity)) || !setequal(cells, colnames(activity))) {
    stop("Gene activity gene identifiers or cell coverage invalid for peaks")
  }
  activity <- activity[, cells, drop = FALSE]
  sizes <- Matrix::colSums(activity)
  scale_factor <- median(sizes)
  if (scale_factor <= 0 || any(sizes == 0)) stop("Zero gene activity library size in peaks")
  normalized <- Seurat::NormalizeData(activity, normalization.method = "LogNormalize",
    scale.factor = scale_factor, verbose = FALSE)
  saveRDS(activity, file.path(destination, "gene_activity_counts.rds"))
  saveRDS(normalized, file.path(destination, "gene_activity_normalized.rds"))
  write.csv(data.frame(assay = "peaks", annotation_source = annotation$source,
    genes = nrow(activity), cells = ncol(activity), scale_factor = scale_factor),
    "qc/gene_activity_summary.csv", row.names = FALSE)
  normalized
}
