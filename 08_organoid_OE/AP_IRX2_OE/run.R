# Run from Analysis_of_organoid. Each stage can be run independently.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Choose raw, prepared, 3I, 3J, 3K, 3L or plots.")
stage <- match.arg(args[1], c("raw", "prepared", "3I", "3J", "3K", "3L", "plots"))
library(ggplot2)
for (file in sort(Sys.glob("AP_IRX2_OE/analysis/*.R"))) source(file)
for (file in sort(Sys.glob("AP_IRX2_OE/figures/*/*.R"))) source(file)
out <- "results/AP_IRX2_OE"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dest <- function(name) file.path(out, name)
input <- function(name) file.path("data/AP_IRX2_OE", name)
if (stage %in% c("raw", "prepared")) {
  library(Seurat)
  if (length(args) < 2) stop("Supply a Cell Ranger root or a prepared Seurat RDS.")
  if (stage == "raw") {
    obj <- integrate_organoids(read_conditions(args[2]))
    saveRDS(obj, dest("integrated.rds"))
    write.csv(table(obj$seurat_clusters, obj$condition), dest("cluster_counts.csv"))
    map <- data.frame(cluster = sort(unique(as.character(obj$seurat_clusters))), celltype = "")
    write.table(map, dest("cluster_template.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (length(args) < 3) {
      message("Integration complete. Review clusters and supply the completed annotation table to prepared mode.")
      quit(save = "no")
    }
  } else obj <- readRDS(args[2])
  obj <- annotate_organoids(obj, if (length(args) >= 3) args[3] else NULL)
  saveRDS(obj, dest("annotated.rds"))
  saveRDS(umap_table(obj), dest("umap.rds"))
  plot_3I(readRDS(dest("umap.rds")), dest("3I.pdf"))
  plot_3J(readRDS(dest("umap.rds")), dest("3J.pdf"))
}
if (stage %in% c("3I", "plots")) plot_3I(readRDS(dest("umap.rds")), dest("3I.pdf"))
if (stage %in% c("3J", "plots")) plot_3J(readRDS(dest("umap.rds")), dest("3J.pdf"))
if (stage == "3K") {
  sets <- intersection_sets(read_genes(input("scenic_positive.txt")),
                            read_genes(input("organoid_up.txt")), read_genes(input("hc_degs.txt")))
  blocks <- heatmap_blocks(sets, if (file.exists(input("order.txt"))) input("order.txt") else NULL)
  genes <- unlist(blocks, use.names = FALSE)
  write.csv(data.frame(code = names(sets), count = lengths(sets)), dest("intersections.csv"), row.names = FALSE)
  write.csv(data.frame(code = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE)),
            dest("membership.csv"), row.names = FALSE)
  writeLines(genes, dest("highlighted.txt"))
  if (length(args) >= 2) {
    avg <- as.matrix(read.csv(args[2], row.names = 1, check.names = FALSE))
  } else {
    library(Seurat)
    avg <- mean_expression(readRDS(dest("annotated.rds")), genes)
  }
  z <- scale_expression(avg, genes)
  write.csv(avg[genes, conditions[3:4]], dest("3K_average.csv"))
  write.csv(z, dest("3K_scaled.csv"))
  labels <- if (file.exists(input("labels.txt"))) read_genes(input("labels.txt")) else NULL
  saveRDS(list(sets = sets, blocks = blocks, z = z, labels = labels), dest("overlap.rds"))
}
if (stage %in% c("3K", "plots"))
  do.call(plot_3K, c(readRDS(dest("overlap.rds")), list(file = dest("3K.pdf"))))
if (stage == "3L") {
  if (file.exists(input("enrichment.csv"))) {
    tab <- read.csv(input("enrichment.csv"))
  } else {
    tab <- enrich_terms(read_genes(dest("highlighted.txt")), read_genes(input("universe.txt")),
                        read.delim(input("term_genes.tsv")))
  }
  write.csv(tab, dest("enrichment.csv"), row.names = FALSE)
}
if (stage %in% c("3L", "plots")) plot_3L(read.csv(dest("enrichment.csv")), dest("3L.pdf"))
