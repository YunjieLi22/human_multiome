source("common.R")
source("figures/style.R")
library(ComplexHeatmap)
library(circlize)
library(grid)

x <- load_final(motifs = TRUE)
lookup <- read.csv("results/motif_data_all.csv")
lookup$gene_name <- toupper(lookup$gene_name)
lookup <- lookup[lookup$motif_name %in% rownames(x[["chromvar"]]), ]

scaled_mean <- function(obj, assay, features, groups) {
  mat <- AverageExpression(obj, assays = assay, features = features,
                           group.by = "group", layer = "data", verbose = FALSE)[[assay]]
  mat <- as.matrix(mat[features, groups, drop = FALSE])
  # Include the original 0.001 reference only during row scaling.
  z <- t(scale(t(cbind(mat, reference = 0.001))))
  z[, groups, drop = FALSE]
}

plot_pair <- function(panel, genes, groups, early = FALSE) {
  ids <- x$newtype_final %in% groups
  if (early) ids <- ids & x$stage == "11"
  obj <- subset(x, cells = colnames(x)[ids])
  obj$group <- ifelse(obj$newtype_final == groups[1], "left", "right")
  stopifnot(setequal(obj$group, c("left", "right")))
  hits <- lookup[lookup$gene_name %in% genes, ]
  hits <- hits[order(match(hits$gene_name, genes)), ]
  missing <- setdiff(genes, intersect(hits$gene_name, rownames(obj[["RNA"]])))
  if (length(missing)) stop("Check RNA and motif identifiers for ", paste(missing, collapse = ", "))
  expr <- scaled_mean(obj, "RNA", genes, c("left", "right"))[hits$gene_name, , drop = FALSE]
  motif <- scaled_mean(obj, "chromvar", hits$motif_name, c("left", "right"))
  rownames(motif) <- hits$gene_name
  colnames(expr) <- colnames(motif) <- unname(display[groups])
  write.csv(data.frame(hits, expr, motif, check.names = TRUE),
            file.path("results", paste0(panel, "_values.csv")), row.names = FALSE)
  block <- function(m, title, colours, labels) {
    ha <- HeatmapAnnotation(Type = groups, col = list(Type = cols_dchc),
                            show_annotation_name = FALSE, show_legend = FALSE)
    Heatmap(m, name = title, col = colours, top_annotation = ha,
            cluster_rows = FALSE, cluster_columns = FALSE,
            show_row_names = labels, row_names_side = "right",
            row_names_gp = gpar(fontface = "italic"), column_names_rot = 45,
            rect_gp = gpar(col = "white", lwd = 0.7))
  }
  rna_col <- colorRamp2(c(-.5, 0, .5, 1, 2), c("#69b2d5", "#b8d2d4", "#f3f5cf", "#de6350", "#d32130"))
  motif_col <- colorRamp2(c(-.5, 0, .1, .3, .75, 1.5),
                         c("#330066", "#3a377e", "#356297", "#6dc369", "#dac745", "#f7c339"))
  hp <- block(expr, "Average expression", rna_col, TRUE) +
    block(motif, "Motif deviation", motif_col, FALSE)
  pdf(sprintf("results/figures/%s.pdf", panel), width = 6, height = 3 + nrow(expr) * .32)
  on.exit(dev.off())
  draw(hp, heatmap_legend_side = "bottom")
}

plot_pair("4F", c("TBX2", "EBF3", "EBF1", "LMX1A", "PROX1", "GATA3"),
          c("Lateral_Pro", "Medial_Pro"), early = TRUE)
plot_pair("4G", c("TBX2", "REST", "NR6A1", "NR3C2", "PBX3", "GATA3",
                  "TCF4", "PBX1", "ISL1", "HES6", "LMX1A"), c("OHC", "IHC"))
