# Read the paired RNA and ATAC data for one age at a time.
source("config/qc_rules.R", local = TRUE)
libraries <- read.delim("config/libraries.tsv", stringsAsFactors = FALSE)
stopifnot(identical(libraries$library_id, names(qc_rules)))

read_library <- function(row, data_dir, annotation) {
  id <- row$library_id
  message("Processing ", id)
  counts <- Read10X_h5(file.path(data_dir, row$matrix))
  obj <- CreateSeuratObject(counts = counts[["Gene Expression"]], assay = "RNA",
                            project = id)
  obj[["ATAC"]] <- CreateChromatinAssay(
    counts = counts$Peaks, sep = c(":", "-"), annotation = annotation,
    fragments = file.path(data_dir, row$fragments)
  )
  DefaultAssay(obj) <- "ATAC"
  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj)
  DefaultAssay(obj) <- "RNA"
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

  # Evaluate all nine comparisons together, including the RNA and MT limits.
  keep <- eval(qc_rules[[id]], envir = obj[[]])
  cells <- colnames(obj)[which(keep)]
  if (!length(cells)) stop("No cells passed QC for ", id)
  obj <- subset(obj, cells = cells)
  obj$orig.ident <- id
  obj$batch <- row$batch
  obj$age <- row$age
  RenameCells(obj, new.names = paste0(id, "#", colnames(obj)))
}

prepare_age <- function(age, data_dir) {
  rows <- libraries[libraries$age == age, , drop = FALSE]
  if (!nrow(rows)) stop("Unknown age: ", age)
  annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
  seqlevels(annotation) <- paste0("chr", seqlevels(annotation))

  # Keep the library ID for fragment matching and merge technical replicates by batch.
  batches <- unique(rows$batch)
  objects <- lapply(batches, function(batch) {
    parts <- lapply(which(rows$batch == batch), function(i) {
      read_library(rows[i, ], data_dir, annotation)
    })
    if (length(parts) == 1) return(parts[[1]])
    obj <- merge(parts[[1]], y = parts[-1])
    obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
    obj
  })
  setNames(objects, batches)
}
