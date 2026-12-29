# Figure S8 | Transfer reference labels to query cells before lineage-specific integration.
# Figure S8: transfer subtype labels and integrate the three lineages.
library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidydr)
library(readr)
library(viridis)
library(scCustomize)
library(pheatmap)
library(data.table)
library(Rsamtools)
library(harmony)
library(grid)
library(scCustomize)
library(future)
library(org.Hs.eg.db)
options(future.globals.maxSize = 160 * 1024^3)
set.seed(123)
options(Seurat.object.assay.version = "v5")
future::plan(future::sequential)

project_dir <- Sys.getenv("COCHLEA_ENDO_WORKDIR")
if (!nzchar(project_dir)) stop("Set COCHLEA_ENDO_WORKDIR")
data_dir <- file.path(project_dir, "data")
out_dir <- file.path(project_dir, "mapped_integrated_all_ages")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ref_files <- c(
  endo       = "combine_endo.rds",
  glial      = "combine_glial.rds",
  immunocyte = "combine_immunocyte_filtered.rds"
)

query_types <- c(
  endo       = "Endothelial_cell",
  glial      = "Glial_cell",
  immunocyte = "Macrophage"
)

# Extract counts and matching metadata across RNA layers
rna_only <- function(x, cells = colnames(x)) {
  assay <- x[["RNA"]]
  
  pieces <- lapply(Layers(assay, search = "^counts"), function(layer) {
    ids <- intersect(Cells(assay, layer = layer), cells)
    if (length(ids) > 0L) {
      LayerData(assay, layer = layer, cells = ids)
    }
  })
  pieces <- Filter(Negate(is.null), pieces)
  
  if (length(pieces) == 1L) {
    counts <- pieces[[1L]]
  } else {
    genes <- Reduce(intersect, lapply(pieces, rownames))
    counts <- do.call(cbind, lapply(pieces, function(m) {
      m[genes, , drop = FALSE]
    }))
  }
  
  stopifnot(!anyDuplicated(colnames(counts)), setequal(colnames(counts), cells))
  
  CreateSeuratObject(
    counts = counts,
    meta.data = x[[]][colnames(counts), , drop = FALSE]
  )
}

# Collect query cells across batches for three lineages
sc_all <- readRDS(file.path(data_dir, "combined.rds"))
md <- sc_all[[]]

keep <- rownames(md)[md$maintype_final %in% unname(query_types)]

sc <- rna_only(sc_all, cells = keep)
rm(sc_all, md)
gc()

print(table(sc$maintype_final))

# Transfer merge_type using all reference cells in the lineage
map_subtypes <- function(ref, qry) {
  genes <- intersect(rownames(ref), rownames(qry))
  ref <- subset(ref, features = genes)
  qry <- subset(qry, features = genes)
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = 3000, verbose = FALSE)
  qry <- NormalizeData(qry, verbose = FALSE)
  
  # Project query cells onto reference RNA PCs
  anchors <- FindTransferAnchors(
    reference = ref,
    query = qry,
    reference.assay = "RNA",
    query.assay = "RNA",
    normalization.method = "LogNormalize",
    reduction = "pcaproject",
    features = VariableFeatures(ref),
    npcs = 30,
    dims = 1:30
  )
  
  TransferData(
    anchorset = anchors,
    refdata = as.character(ref$merge_type),
    dims = 1:30
  )
}

# Integrate annotated query cells by batch
integrate_query <- function(qry, lineage) {
  obj <- qry
  obj$integration_batch <- as.character(obj$batch)
  stopifnot(!anyNA(obj$integration_batch), all(nzchar(obj$integration_batch)))
  
  obj[["RNA"]] <- split(obj[["RNA"]], f = factor(obj$integration_batch))
  
  # Choose parameters based on the smallest batch
  batch_sizes <- table(obj$integration_batch)
  n_min <- min(batch_sizes)
  stopifnot(length(batch_sizes) >= 2L, n_min >= 2L)
  dims_use <- seq_len(min(30L, n_min - 1L))
  k_score <- min(30L, n_min - 1L)
  k_weight <- min(100L, floor(n_min / 2))
  
  print(sort(batch_sizes))
  
  # Share preprocessing and PCA across integration methods
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
  features_use <- VariableFeatures(obj)
  obj <- ScaleData(obj, features = features_use, verbose = FALSE)
  obj <- RunPCA(obj, features = features_use,
                npcs = length(dims_use), verbose = FALSE)
  
  for (name in c("rpca", "cca")) {
    method <- if (name == "rpca") RPCAIntegration else CCAIntegration
    message(lineage, " running ", toupper(name))
    
    obj <- IntegrateLayers(
      object = obj,
      method = method,
      assay = "RNA",
      orig.reduction = "pca",
      new.reduction = paste0("integrated.", name),
      features = features_use,
      dims = dims_use,
      k.score = k_score,
      k.weight = k_weight,
      verbose = TRUE
    )
  }
  
  message(lineage, " running Harmony")
  obj <- IntegrateLayers(
    object = obj,
    method = HarmonyIntegration,
    assay = "RNA",
    orig.reduction = "pca",
    new.reduction = "harmony.layers",
    verbose = TRUE
  )
  
  stopifnot(
    identical(colnames(obj), colnames(qry)),
    !anyNA(obj$merge_type),
    all(c("integrated.rpca", "harmony.layers", "integrated.cca") %in% Reductions(obj))
  )
  obj
}

# Transfer labels, integrate and save each lineage
for (lineage in names(ref_files)) {
  message("\nStarting lineage ", lineage)
  ref <- rna_only(readRDS(file.path(data_dir, ref_files[[lineage]])))
  qry_cells <- colnames(sc)[sc$maintype_final == query_types[[lineage]]]
  qry <- subset(sc, cells = qry_cells)
  stopifnot(!anyNA(ref$merge_type))

  pred <- map_subtypes(ref, qry)
  stopifnot(setequal(rownames(pred), colnames(qry)))
  pred <- pred[colnames(qry), , drop = FALSE]
  qry$annotation_source <- "mapped"
  # Use the predicted labels to group query cells in the downstream panel scripts.
  qry$merge_type <- as.character(pred$predicted.id)
  qry$transfer_score <- pred$prediction.score.max
  rm(ref, pred)

  obj <- integrate_query(qry, lineage)
  print(table(obj$merge_type, obj$annotation_source))

  output <- file.path(out_dir, paste0(lineage, "_mapped_integrated.rds"))
  saveRDS(obj, output)
  message("Saved ", output)

  rm(qry, obj)
  gc()
}
