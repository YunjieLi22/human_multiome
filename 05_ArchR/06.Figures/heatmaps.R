library(ComplexHeatmap)
library(circlize)
library(grid)

peak_colors <- c(Promoter = "#1b9ad0", Distal = "#fb6f2e", Exonic = "#a5d150",
                 Intronic = "#85499b", Unknown = "#999999")
blue <- colorRamp2(c(-2, -1, 0, 0.5, 1, 2),
                   c("#000000", "#080F24", "#102A56", "#145DA0", "#7fc9c3", "#d7f2e2"))
access <- colorRamp2(c(-2, -1, -0.5, 0.5, 1, 2),
                     c("#406baa", "#16b0fe", "#97cfe9", "#ddd3ac", "#f8bb3a", "#a31d1d"))

panel_pdf <- function(id, width, height, code) {
  path <- file.path(out, "figures")
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  pdf(file.path(path, paste0(id, ".pdf")), width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off())
  force(code)
}

matrix_panel <- function(x, linked = FALSE, gene = FALSE, vertical = FALSE) {
  is_reh <- dataset == "reh"
  limit <- if (is_reh) 5 else 2
  if (gene) {
    palette <- colorRamp2(c(-limit, 0, limit), c("#440154", "#B73779", "#FDE725"))
    split <- factor(x$dominant, levels = groups)
    annotation <- list(Cell_type = split)
    colors <- list(Cell_type = colors_ct)
  } else {
    palette <- if (linked) access else blue
    split <- factor(x$annotation$dominant, levels = groups)
    annotation <- list(Cell_type = split, Peak_type = x$annotation$peakType)
    colors <- list(Cell_type = colors_ct, Peak_type = peak_colors)
  }
  ha <- HeatmapAnnotation(df = as.data.frame(annotation), col = colors,
      which = if (vertical) "row" else "column", show_annotation_name = FALSE,
      simple_anno_size = unit(3, "mm"))
  title <- paste(format(nrow(x$z), big.mark = ","), if (gene) "genes" else "cCREs")
  Heatmap(if (vertical) x$z else t(x$z), col = palette,
          name = if (gene) "Expression Z-score" else "Accessibility Z-score",
          cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
          cluster_row_slices = FALSE, show_row_names = FALSE, show_column_names = FALSE,
          row_split = if (vertical) split, column_split = if (!vertical) split,
          top_annotation = if (!vertical) ha, left_annotation = if (vertical) ha,
          row_title = NULL, column_title = if (!vertical) NULL else title,
          gap = unit(0.6, "mm"), use_raster = TRUE, raster_quality = 2,
          raster_resize_mat = TRUE, raster_by_magick = FALSE,
          heatmap_legend_param = list(direction = "horizontal"))
}

plot_all <- function(id, vertical = FALSE) {
  x <- readRDS(file.path(out, "all_ccres.rds"))
  panel_pdf(id, if (vertical) 8 else 13, if (vertical) 13 else 6, {
    draw(matrix_panel(x, vertical = vertical), heatmap_legend_side = "bottom",
         column_title = if (!vertical) paste(format(nrow(x$z), big.mark = ","), "cCREs") else NULL)
  })
}

plot_linked <- function(id) {
  atac <- readRDS(file.path(out, "linked_ccres.rds"))
  rna <- readRDS(file.path(out, "linked_genes.rds"))
  panel_pdf(id, 13, 9, {
    a <- matrix_panel(atac, linked = TRUE)
    b <- matrix_panel(rna, linked = TRUE, gene = TRUE)
    title <- sprintf("%s linked cCREs     %s linked genes",
                     format(nrow(atac$z), big.mark = ","), format(nrow(rna$z), big.mark = ","))
    # Independent column counts and ordering for cCREs and genes.
    layout <- grid.layout(2, 1)
    grid.newpage()
    pushViewport(viewport(layout = layout))
    for (i in 1:2) {
      pushViewport(viewport(layout.pos.row = i))
      draw(if (i == 1) a else b, newpage = FALSE, heatmap_legend_side = "bottom",
           column_title = if (i == 1) title else "Linked gene expression",
           show_annotation_legend = TRUE, legend_grouping = "original")
      popViewport()
    }
    popViewport()
  })
}

plot_motifs <- function(id) {
  m <- readRDS(file.path(out, "motifs.rds"))$specific
  if (!nrow(m)) stop("No specific motifs to plot.")
  panel_pdf(id, 7, 11, {
    ha <- HeatmapAnnotation(Cell_type = colnames(m), col = list(Cell_type = colors_ct),
                            show_annotation_name = FALSE, show_legend = FALSE)
    draw(Heatmap(m, name = "Enrichment", top_annotation = ha,
                 col = colorRamp2(seq(0, 2, length.out = 4),
                                  c("#FFF7BC", "#FEC44F", "#D95F0E", "#7F0000")),
                 cluster_rows = FALSE, cluster_columns = FALSE,
                 row_names_gp = gpar(fontsize = min(8, 620 / nrow(m))),
                 column_names_gp = gpar(fontsize = 7), column_names_rot = 45,
                 heatmap_legend_param = list(direction = "horizontal")),
         heatmap_legend_side = "bottom")
  })
}
