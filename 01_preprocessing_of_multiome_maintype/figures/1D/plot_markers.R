# Figure 1D | Main cell-type markers in the pooled multiome object.
source("figures/common.R", local = TRUE)

# Use the same scaled DotPlot statistic for RNA and gene activity.
marker_values <- function(obj, markers, assay, value_name) {
  DefaultAssay(obj) <- assay
  p <- DotPlot(obj, features = markers)
  wide <- tidyr::pivot_wider(
    p$data[, c("features.plot", "id", "avg.exp.scaled")],
    names_from = id, values_from = avg.exp.scaled, values_fill = NA
  )
  mat <- as.matrix(wide[, -1, drop = FALSE])
  rownames(mat) <- as.character(wide$features.plot)
  reshape2::melt(mat, varnames = c("Gene", "Celltype"), value.name = value_name)
}

marker_plot <- function(combined_data) {
  cols4 <- c("#6FAED0", "#D1E5F0", "#F9CBB1", "#DD6F59", "#d72c23")
  ggplot(combined_data, aes(x = Gene, y = Celltype)) +
    geom_point(
      aes(fill = Activities, size = Expression),
      shape = 21,
      color = "black",
      stroke = 0.5
    ) +
    geom_hline(
      yintercept = seq(1.5, length(unique(combined_data$Celltype)) - 0.5, by = 1),
      color = "gray80",
      linewidth = 0.5
    ) +
    geom_hline(
      yintercept = 0.5,
      color = "black",
      linewidth = 0.5
    ) +
    scale_fill_gradientn(colors = cols4) +
    scale_size(range = c(1, 10)) +
    scale_x_discrete(
      position = "top",
      breaks = levels(factor(combined_data$Gene)),
      expand = c(0, 0.5)
    ) +
    theme_minimal() +
    theme(
      axis.text.x.top = element_text(
        angle = 45,
        hjust = 0,
        vjust = 0.5,
        margin = margin(b = 5)
      ),
      axis.text.y.left = element_text(margin = margin(r = 5)),
      axis.ticks.x.top = element_line(color = "black"),
      axis.ticks.length.x = grid::unit(0.2, "cm"),
      axis.line = element_line(color = "black"),
      axis.line.y = element_line(),
      axis.line.x = element_line(linewidth = 0.5),
      axis.title.x.top = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    labs(fill = "Activities", size = "Expression") +
    coord_fixed(ratio = 1)
}

plot_1D <- function(obj, genes = NULL, file = "results/1D_markers.pdf",
                    marker_file = "data/markers_representative.csv",
                    csv = file.path(dirname(file), "markers_multiome_combine.csv")) {
  if (is.null(genes)) {
    markers_representative <- readr::read_csv(marker_file, show_col_types = FALSE)
    genes <- markers_representative[["genes"]]
  }
  if (!length(genes) || anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes)) {
    stop("Provide unique, nonempty gene symbols in the genes column.")
  }
  Idents(obj) <- factor(obj$maintype_final, levels = rev(names(cols1)))
  melt_A <- marker_values(obj, genes, "RNA", "Expression")
  melt_B <- marker_values(obj, genes, "gene_activity", "Activities")
  combined_data <- merge(melt_A, melt_B, by = c("Gene", "Celltype"))
  dir.create(dirname(csv), recursive = TRUE, showWarnings = FALSE)
  write.csv(combined_data, file = csv)
  save_panel(marker_plot(combined_data), file, max(10, length(genes) * 0.42 + 4), 7)
}
