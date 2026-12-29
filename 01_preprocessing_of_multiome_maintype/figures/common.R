# Shared palette and display order from the original merged object.
cols1 <- c(
  Hair_cell = "#3b9349", Endothelial_cell = "#fffc5c", Pericyte = "#245f6f",
  Macrophage = "#966c5e", Melanocyte = "#e38bc8", Neuron = "#50bdd1",
  Roof_cell = "#b358f1", Glial_cell = "#d64a3d", "Mitotic Fib" = "#bfc678",
  Fibroblast = "#e4e9e5", Floor_cell = "#f3b643"
)
short_labels <- setNames(c("HC", "EnC", "PeC", "M", "MeC", "SGN", "REC", "GC",
                           "Mitotic Fib", "Fib", "FEC"), names(cols1))
main_types <- function(x) {
  groups <- factor(as.character(x), levels = names(cols1))
  if (!length(groups) || anyNA(groups)) stop("Check the labels in maintype_final.")
  groups
}

save_panel <- function(p, file, width, height) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, plot = p, width = width, height = height, units = "in")
  invisible(p)
}
