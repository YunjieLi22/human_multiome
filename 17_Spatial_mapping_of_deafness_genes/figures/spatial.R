library(ggplot2)

plot_section <- function(panel, week, args, score = "all_HL_genes_combined") {
  sections <- read.csv("analysis/sections.csv")
  choices <- sections$qs[sections$timepoint == paste0(week, "W")]
  if (!length(args)) {
    if (week == 10) args <- "W10_1L" else stop("Select a section from ", paste(choices, collapse = ", "))
  }
  qs <- args[1]
  stopifnot(qs %in% choices, length(args) %in% c(1, 5))
  folder <- file.path("result", qs)
  xy <- read.csv(file.path(folder, "coords.csv"), colClasses = c(barcode = "character"))
  scores <- read.csv(file.path(folder, "scDRS_norm_score.csv"),
                     check.names = FALSE, colClasses = "character")
  index <- match(xy$barcode, scores[[1]])
  stopifnot(score %in% names(scores), !anyNA(index),
            !anyDuplicated(xy$barcode), !anyDuplicated(scores[[1]]))
  xy$score <- as.numeric(scores[[score]][index])
  xy <- xy[order(xy$score), ]

  p <- ggplot(xy, aes(x, y)) +
    geom_point(aes(colour = score), size = 0.3, shape = 19, stroke = 0.2) +
    scale_colour_gradientn(
      name = "Disease score",
      colours = c("#3A1A70", "#4B27A2", "lightgray", "#d73027", "#8B0000"),
      values = scales::rescale(c(-5, -2.5, 0, 2.5, 5)),
      limits = c(-5, 5), breaks = c(-5, 0, 5),
      oob = scales::squish, na.value = "lightgrey"
    ) +
    geom_point(data = subset(xy, means_subtype_rename == "Bone"),
               colour = "#8CA0AF", size = 0.3, shape = 19, stroke = 0.2) +
    coord_equal() + theme_void() +
    ggtitle(paste(week, "PCW")) +
    theme(plot.background = element_rect(fill = "black", colour = NA),
          panel.background = element_rect(fill = "black", colour = NA),
          text = element_text(colour = "white"), legend.position = "top",
          legend.text = element_text(colour = "white"))
  prefix <- file.path(folder, paste(panel, qs, sep = "_"))
  if (length(args) == 5) {
    b <- as.numeric(args[2:5])
    stopifnot(all(is.finite(b)), b[1] < b[2], b[3] < b[4])
    region <- subset(xy, x >= b[1] & x <= b[2] & y >= b[3] & y <= b[4])
    if (!nrow(region)) stop("No spots in the selected region")
    zoom <- p + coord_equal(xlim = b[1:2], ylim = b[3:4], expand = FALSE) +
      theme(legend.position = "none", plot.title = element_blank())
    ggsave(paste0(prefix, "_zoom.pdf"), zoom, width = 6, height = 5)
    p <- p + annotate("rect", xmin = b[1], xmax = b[2], ymin = b[3], ymax = b[4],
                      colour = "white", fill = NA, linewidth = 0.6)
  }
  ggsave(paste0(prefix, ".pdf"), p, width = 10, height = 8)
  ggsave(paste0(prefix, ".png"), p, width = 10, height = 8, dpi = 130)
}
