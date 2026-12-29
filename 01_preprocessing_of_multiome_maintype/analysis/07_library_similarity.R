# Figure S1E | Library-level RNA correlations in the snMultiome-seq object.
s1e_library_groups <- function(ids) {
  key <- tolower(gsub("_", "-", ids, fixed = TRUE))
  if (anyDuplicated(key)) stop("Library IDs collide after replacing underscores with hyphens.")
  groups <- list(
    pcw11 = ids[grepl("^pcw(10|11)($|-)", key)],
    pcw14 = ids[grepl("^pcw14($|-)", key)],
    pcw16 = ids[grepl("^pcw(16|17)($|-)", key)]
  )
  if (!identical(lengths(groups), c(pcw11 = 5L, pcw14 = 5L, pcw16 = 9L)) ||
      length(ids) != 19L) {
    stop("Expected 5, 5 and 9 libraries. Check sample IDs or use sample_col = 'orig.ident'.")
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

library_similarity <- function(obj, sample_col = "sample", out = "results/S1E") {
  meta <- obj[[]]
  if (!sample_col %in% names(meta)) stop("Missing library field: ", sample_col)
  ids <- as.character(meta[[sample_col]])
  if (anyNA(ids) || any(!nzchar(ids))) stop("Missing library IDs.")
  groups <- s1e_library_groups(sort(unique(ids)))
  xy <- SeuratObject::Embeddings(obj, "wnn.umap")[, 1:2, drop = FALSE]
  stopifnot(setequal(rownames(xy), rownames(meta)))
  cells <- data.frame(x = xy[, 1], y = xy[, 2], library = ids[match(rownames(xy), rownames(meta))])

  # Restrict the calculation to RNA while leaving all assays in the source object intact.
  genes <- rownames(SeuratObject::LayerData(obj, assay = "RNA", layer = "data"))
  if (!length(genes)) stop("Supply a normalized, joined RNA data layer.")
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
