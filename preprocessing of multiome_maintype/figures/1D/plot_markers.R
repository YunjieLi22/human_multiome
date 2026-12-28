# Figure 1D | Retrieve scaled group means from Seurat's DotPlot.
source("figures/common.R", local = TRUE)

marker_values <- function(obj, genes, assay) {
  p <- DotPlot(obj, features = genes, assay = assay)
  d <- p$data[, c("features.plot", "id", "avg.exp.scaled")]
  names(d) <- c("gene", "type", "value")
  d
}

# Adaptation for the two encodings in the supplied panel.
combine_scores <- function(rna, activity, genes) {
  keys <- c("gene", "type")
  if (anyDuplicated(rna[keys]) || anyDuplicated(activity[keys])) {
    stop("Each gene and cell type must occur once per assay.")
  }
  d <- merge(rna, activity, by = keys, all = TRUE, suffixes = c("_rna", "_activity"))
  if (!all(is.finite(d$value_rna)) || !all(is.finite(d$value_activity))) {
    stop("Check for missing groups or genes with constant expression or activity.")
  }
  d$gene <- factor(d$gene, levels = genes)
  d$type <- factor(d$type, levels = rev(names(cols1)))
  d
}

marker_plot <- function(d) {
  ggplot(d, aes(gene, type, size = value_rna, fill = value_activity)) +
    geom_point(shape = 21, colour = "grey35", stroke = 0.25) +
    scale_size_continuous("Expression", range = c(1.3, 5.6)) +
    scale_fill_gradient2("Gene activities", low = "#6FAED0", mid = "#F2F2F2",
                         high = "#D73027", midpoint = 0) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(labels = short_labels) +
    guides(size = guide_legend(override.aes = list(fill = "white"))) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, vjust = 0),
          axis.ticks = element_blank(), panel.grid.major = element_line(colour = "grey90"),
          legend.position = "bottom")
}

plot_1D <- function(obj, genes, file = "results/1D_markers.pdf") {
  genes <- unique(as.character(genes))
  if (!length(genes)) stop("Provide the ordered marker genes.")
  shared <- intersect(rownames(obj[["RNA"]]), rownames(obj[["gene_activity"]]))
  missing <- setdiff(genes, shared)
  if (length(missing)) stop("Missing from one or both assays: ", paste(missing, collapse = ", "))
  Idents(obj) <- main_types(obj$maintype_final)
  rna <- marker_values(obj, genes, "RNA")
  activity <- marker_values(obj, genes, "gene_activity")
  d <- combine_scores(rna, activity, genes)
  save_panel(marker_plot(d), file, max(8, length(genes) * 0.23), 5)
}
