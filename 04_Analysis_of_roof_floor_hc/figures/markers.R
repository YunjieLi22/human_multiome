library(ComplexHeatmap)
library(circlize)
library(grid)
source("figures/style.R")

marker_data <- function(panel) {
  path <- sprintf("data/%s_genes.txt", panel)
  if (!file.exists(path)) stop("Supply the ordered manuscript gene symbols in ", path)
  genes <- unique(trimws(readLines(path, warn = FALSE)))
  genes <- genes[nzchar(genes)]
  obj <- joint()
  DefaultAssay(obj) <- "RNA"
  stopifnot(all(genes %in% rownames(obj)), all(obj$subtype_merge %in% types))
  Idents(obj) <- factor(obj$subtype_merge, levels = types)
  d <- DotPlot(obj, features = genes, assay = "RNA")$data
  to_matrix <- function(v) {
    m <- matrix(NA_real_, length(genes), length(types), dimnames = list(genes, types))
    m[cbind(match(d$features.plot, genes), match(d$id, types))] <- v
    m
  }
  list(z = to_matrix(d$avg.exp.scaled), pct = to_matrix(d$pct.exp))
}
