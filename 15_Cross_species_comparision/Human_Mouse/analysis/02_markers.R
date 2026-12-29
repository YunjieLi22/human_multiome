library(Seurat)
source("analysis/00_cell_types.R")

# The first marker table corresponds to human_pcw16_17.
markers <- readRDS("data/human_mouse_cells_markers_rna_wilcox.rds")
markers <- lapply(markers[1:2], function(d) {
  d <- subset(d, avg_log2FC > 0.585 & p_val < 0.05)
  split(as.character(d$gene), as.character(d$cluster))
})
types <- names(celltype_color)
compare <- function(op) {
  unlist(lapply(types, function(ct) {
    op(markers[[1]][[ct]], markers[[2]][[ct]])
  }), use.names = FALSE)
}
genes <- list(Conserved = compare(intersect), Human_only = compare(setdiff),
              Mouse_only = compare(function(h, m) setdiff(m, h)))
stopifnot(all(lengths(genes) > 0))

# Sample within each species using its own cell identities.
objects <- lapply(load_species(), function(x) {
  Idents(x) <- "celltype2"
  x <- subset(x, downsample = 50)
  x <- ScaleData(x, assay = "RNA")
  levels(x) <- types
  x
})
dir.create("results", showWarnings = FALSE)
saveRDS(list(objects = objects, genes = genes), "results/7I_markers.rds")
