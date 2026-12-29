# Figure S1E | Library-level RNA correlations in the scRNA-seq object.
s1e_library_groups <- function(ids) {
  key <- tolower(gsub("_", "-", ids, fixed = TRUE))
  if (anyDuplicated(key)) stop("Library IDs collide after replacing underscores with hyphens.")
  groups <- lapply(c("pcw11", "pcw14", "pcw16"), function(prefix) {
    ids[startsWith(key, paste0(prefix, "-"))]
  })
  names(groups) <- c("PCW11", "PCW14", "PCW16")
  if (length(ids) != 12L || any(lengths(groups) != 4L)) {
    stop("Expected four libraries per PCW11, PCW14 and PCW16 group. Check sample_col.")
  }
  groups
}

s1e_labels <- function(r, p) {
  stars <- matrix("", nrow(p), ncol(p), dimnames = dimnames(p))
  for (cut in c(0.05, 0.01, 0.001)) {
    idx <- !is.na(p) & p < cut
    stars[idx] <- paste0(stars[idx], "*")
  }
  matrix(paste0(stars, "\n", round(r, 2)), nrow(r), dimnames = dimnames(r))
}

library_similarity <- function(obj, sample_col = "sample", out = "results/S1E",
                               features = c("notebook", "union")) {
  meta <- obj[[]]
  if (!sample_col %in% names(meta)) stop("Missing library field: ", sample_col)
  ids <- as.character(meta[[sample_col]])
  if (anyNA(ids) || any(!nzchar(ids))) stop("Missing library IDs.")
  groups <- s1e_library_groups(sort(unique(ids)))
  xy <- SeuratObject::Embeddings(obj, "harmony.umap")[, 1:2, drop = FALSE]
  stopifnot(setequal(rownames(xy), rownames(meta)))
  cells <- data.frame(x = xy[, 1], y = xy[, 2], library = ids[match(rownames(xy), rownames(meta))])

  # The notebook obtained its feature list from the first normalized RNA layer.
  features <- match.arg(features)
  layers <- SeuratObject::Layers(obj[["RNA"]], search = "^data($|[.])")
  if (!length(layers)) stop("No normalized RNA data layer.")
  genes <- rownames(SeuratObject::LayerData(obj[["RNA"]], layer = layers[1]))
  if (length(layers) > 1L) {
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA", layers = "data", new = "data")
    if (features == "union") genes <- rownames(SeuratObject::LayerData(obj[["RNA"]], layer = "data"))
  }
  avg <- Seurat::AverageExpression(obj, assays = "RNA", features = genes,
                                   group.by = sample_col, layer = "data")$RNA
  # Seurat may replace underscores in grouping labels with hyphens.
  key <- function(x) gsub("_", "-", x, fixed = TRUE)
  ordered <- unlist(groups, use.names = FALSE)
  idx <- match(key(ordered), key(colnames(avg)))
  if (anyNA(idx) || anyDuplicated(idx)) stop("Check AverageExpression library names.")
  avg <- as.matrix(avg[, idx, drop = FALSE])
  colnames(avg) <- ordered
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(avg, file.path(out, "mean_RNA.rds"))
  results <- lapply(names(groups), function(g) {
    libs <- groups[[g]]
    fit <- Hmisc::rcorr(avg[, libs, drop = FALSE], type = "pearson")
    write.csv(fit$r, file.path(out, paste0(g, "_r.csv")))
    write.csv(fit$P, file.path(out, paste0(g, "_p.csv")))
    list(r = fit$r, p = fit$P, labels = s1e_labels(fit$r, fit$P),
         cells = cells[cells$library %in% libs, , drop = FALSE])
  })
  names(results) <- names(groups)
  saveRDS(results, file.path(out, "library_similarity.rds"))
  invisible(results)
}
