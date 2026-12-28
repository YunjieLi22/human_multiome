# Figure S1D | Normalize counts within each sample, including rare cell types.
source("figures/common.R", local = TRUE)

proportion_table <- function(meta, group_by = "orig.ident", sample_order = NULL) {
  groups <- as.character(meta[[group_by]])
  if (length(groups) != nrow(meta) || anyNA(groups) || any(!nzchar(groups))) {
    stop("Missing sample IDs in ", group_by)
  }
  if (is.null(sample_order)) sample_order <- unique(groups)
  if (anyDuplicated(sample_order) || !setequal(groups, sample_order)) {
    stop("Supply each observed sample exactly once in sample_order.")
  }
  sample <- factor(groups, levels = sample_order)
  counts <- table(Sample = sample, CellType = main_types(meta$maintype_final))
  d <- as.data.frame(counts, responseName = "Number")
  d$Proportion <- as.vector(prop.table(counts, margin = 1))
  d
}

plot_S1D <- function(obj, group_by = "orig.ident", sample_order = NULL,
                     labels = NULL, file = "results/S1D_proportions.pdf") {
  d <- proportion_table(obj[[]], group_by, sample_order)
  if (is.null(labels)) labels <- levels(d$Sample)
  if (length(labels) != nlevels(d$Sample)) stop("Provide one label per sample.")
  p <- ggplot(d, aes(Sample, Number, fill = CellType)) +
    geom_bar(stat = "identity", width = 0.8, position = "fill") +
    scale_fill_manual(values = cols1, labels = short_labels, name = NULL) +
    scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(labels = labels) +
    theme_bw() +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = NULL, y = "Cell proportion")
  save_panel(p, file, max(6, nlevels(d$Sample) * 0.45 + 2), 4.5)
  invisible(d)
}
