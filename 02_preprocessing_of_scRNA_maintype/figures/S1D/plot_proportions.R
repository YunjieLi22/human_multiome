# Figure S1D | Count cells within each scRNA-seq sample.
source("figures/common.R", local = TRUE)

plot_S1D <- function(scRNA, sample_col = "orig.ident", type_col = "maintype",
                     sample_order = NULL, labels = NULL, file = "results/S1D_proportions.pdf") {
  meta <- scRNA[[]]
  ids <- as.character(meta[[sample_col]])
  if (length(ids) != nrow(meta) || anyNA(ids) || any(!nzchar(ids))) stop("Check sample IDs.")
  if (is.null(sample_order)) sample_order <- sort(unique(ids))
  if (!setequal(sample_order, ids) || anyDuplicated(sample_order)) stop("Check sample order.")
  if (is.null(labels)) labels <- sample_order
  stopifnot(length(labels) == length(sample_order))
  counts <- table(Sample = factor(ids, levels = sample_order),
                  CellType = main_types(meta[[type_col]]))
  d <- as.data.frame(counts, responseName = "Number")
  d$Proportion <- as.vector(prop.table(counts, 1))
  p <- ggplot(d, aes(Sample, Number, fill = CellType)) +
    geom_bar(stat = "identity", width = 0.8, aes(group = CellType), position = "fill") +
    scale_fill_manual(values = cols1, labels = short_labels) +
    scale_x_discrete(labels = labels) +
    scale_y_continuous(labels = scales::percent) +
    theme_bw() +
    labs(x = "", y = "Cell proportion", title = "scRNA-seq") +
    theme(panel.grid = element_blank(), axis.text = element_text(size = 12, colour = "black"),
          axis.title.y = element_text(size = 12, colour = "black"),
          panel.border = element_rect(linewidth = 1, colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 0.8, vjust = 0.6))
  save_panel(p, file, 9, 4.5)
  invisible(d)
}
