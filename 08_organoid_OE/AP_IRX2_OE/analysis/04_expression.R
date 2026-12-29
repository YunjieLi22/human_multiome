# Optional cell-level screen. Use the original upregulated list for manuscript replication.
screen_up <- function(obj, min_pct, min_logfc, max_padj) {
  DefaultAssay(obj) <- "RNA"
  de <- FindMarkers(obj, group.by = "condition", ident.1 = conditions[4],
                    ident.2 = conditions[3], test.use = "wilcox", min.pct = min_pct,
                    logfc.threshold = min_logfc, only.pos = TRUE)
  de[de$p_val_adj < max_padj & de$avg_log2FC > min_logfc, , drop = FALSE]
}

mean_expression <- function(obj, genes) {
  selected <- subset(obj, cells = colnames(obj)[obj$condition %in% conditions[3:4]])
  selected$contrast <- ifelse(selected$condition == conditions[3], "AP", "API")
  avg <- AverageExpression(selected, assays = "RNA", features = genes, layer = "data",
                           group.by = "contrast", verbose = FALSE)$RNA
  mat <- as.matrix(avg[, c("AP", "API"), drop = FALSE])
  colnames(mat) <- conditions[3:4]
  mat
}

scale_expression <- function(mat, genes) {
  missing <- setdiff(genes, rownames(mat))
  if (length(missing)) stop("Missing RNA genes: ", paste(missing, collapse = ", "))
  mat <- mat[genes, conditions[3:4], drop = FALSE]
  z <- t(scale(t(cbind(mat, ref = rep(0.001, nrow(mat))))))
  if (any(!is.finite(z))) stop("Check constant or missing expression rows.")
  z[, 1:2, drop = FALSE]
}
