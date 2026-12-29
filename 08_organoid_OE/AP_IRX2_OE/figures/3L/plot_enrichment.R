plot_3L <- function(tab, file, terms = readLines("AP_IRX2_OE/config/terms.txt")) {
  stopifnot(all(c("term", "count", "enrichment", "p_value") %in% names(tab)))
  missing <- setdiff(terms, tab$term)
  if (length(missing)) stop("Missing terms: ", paste(missing, collapse = ", "))
  if (anyDuplicated(tab$term[tab$term %in% terms])) stop("Supply one row per selected term.")
  d <- tab[match(terms, tab$term), ]
  stopifnot(all(d$p_value >= 0 & d$p_value <= 1), all(d$count > 0))
  d$term <- factor(d$term, levels = rev(terms))
  d$score <- -log10(pmax(d$p_value, .Machine$double.xmin))
  p <- ggplot(d, aes(enrichment, term, size = count, color = score)) +
    geom_point() + scale_size_continuous("Gene number", range = c(2.5, 8)) +
    scale_color_gradientn(expression(-log[10](italic(P))), colors = c("#1879B4", "#FAFAFA", "#F03123")) +
    scale_y_discrete(labels = function(x) vapply(x, function(t) paste(strwrap(t, 24), collapse = "\n"), "")) +
    labs(x = "Enrichment score", y = NULL) + theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey93"))
  ggsave(file, p, width = 5.5, height = 6)
}
