order_genes <- function(means) {
  z <- row_z(means)
  if (!nrow(z)) stop("No variable linked genes.")
  dominant <- max.col(z, ties.method = "first")
  idx <- unlist(lapply(seq_len(ncol(z)), function(i) {
    ix <- which(dominant == i)
    if (length(ix) < 2) return(ix)
    tree <- hclust(dist(z[ix, , drop = FALSE], method = "euclidean"), method = "complete")
    ix[tree$order]
  }))
  list(z = z[idx, , drop = FALSE], dominant = colnames(z)[dominant[idx]])
}

linked_expression <- function(proj) {
  pairs <- readRDS(file.path(out, "linked_pairs.rds"))
  gene_ids <- unique(pairs$idxRNA)
  target <- S4Vectors::metadata(pairs)$geneSet$name[gene_ids]
  se <- getMatrixFromProject(proj, useMatrix = "GeneIntegrationMatrix")
  symbols <- as.character(rowData(se)$name)
  idx <- gene_ids
  if (!identical(as.character(symbols[idx]), as.character(target))) {
    if (any(duplicated(symbols) & symbols %in% target)) stop("Ambiguous gene symbol mapping.")
    idx <- match(target, symbols)
  }
  stopifnot(!anyNA(idx))
  x <- assay(se)[idx, , drop = FALSE]
  type <- as.data.frame(getCellColData(proj))[colnames(x), field]
  stopifnot(!anyNA(type), all(groups %in% type))
  means <- do.call(cbind, lapply(groups, function(g) Matrix::rowMeans(x[, type == g, drop = FALSE])))
  dimnames(means) <- list(target, groups)
  rna <- order_genes(means)
  saveRDS(rna, file.path(out, "linked_genes.rds"))
  write.csv(data.frame(gene = rownames(rna$z), dominant = rna$dominant, rna$z),
            file.path(out, "linked_genes.csv"), row.names = FALSE)
  atac <- readRDS(file.path(out, "linked_ccres.rds"))
  full <- readRDS(file.path(out, "all_ccres.rds"))
  summary <- data.frame(all_plotted = nrow(full$z), pairs = nrow(pairs),
                        linked_peaks = length(unique(pairs$idxATAC)), plotted_peaks = nrow(atac$z),
                        linked_genes = length(gene_ids), plotted_genes = nrow(rna$z))
  write.csv(summary, file.path(out, "counts.csv"), row.names = FALSE)
}
