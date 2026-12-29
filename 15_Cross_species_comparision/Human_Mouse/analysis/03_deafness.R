library(Seurat)
source("analysis/00_cell_types.R")

sets <- readRDS("data/all_HL_genes.rds")
for (key in c("Auditory.Neuropathy", "Modifiers")) {
  names(sets)[names(sets) == key] <- paste0(key, ".Nonsyndromic")
}
sets <- sets[!names(sets) %in% c("Mitochondrial.Nonsyndromic",
                                 "Jervell_Lange_Nielsen.Syndrome")]
# Preserve the positional exclusion in the original ordered list.
sets <- sets[-(6:9)]
d <- stack(sets)
d <- d[!duplicated(d$values), ]
annotation <- data.frame(
  Subtype = sub("[.](nonsyndromic|Nonsyndromic|Syndrome)$", "", d$ind),
  Category = ifelse(grepl("[.]Syndrome$", d$ind), "Syndrome", "nonsyndromic"),
  row.names = d$values
)
objects <- lapply(load_species(), function(x) {
  if (inherits(x[["RNA"]], "Assay5")) x <- JoinLayers(x)
  NormalizeData(x)
})
genes <- intersect(rownames(objects$Human), rownames(annotation))
genes <- intersect(genes, rownames(objects$Mouse))
annotation <- annotation[genes, , drop = FALSE]
annotation <- annotation[order(annotation$Category, annotation$Subtype), , drop = FALSE]
means <- lapply(objects, function(x) {
  m <- AverageExpression(x, features = genes, group.by = "celltype2", assays = "RNA")$RNA
  colnames(m) <- gsub("-", "_", colnames(m), fixed = TRUE)
  as.matrix(m[rownames(annotation), names(celltype_color), drop = FALSE])
})
dir.create("results", showWarnings = FALSE)
saveRDS(list(means = means, annotation = annotation), "results/S12A_expression.rds")
