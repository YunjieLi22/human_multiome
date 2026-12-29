# Optional over-representation analysis with an explicit tested-gene universe.
enrich_terms <- function(genes, universe, annotation) {
  stopifnot(all(c("term", "gene") %in% names(annotation)))
  universe <- unique(universe)
  genes <- intersect(genes, universe)
  if (!length(genes)) stop("No selected genes in the supplied universe.")
  sets <- split(annotation$gene, annotation$term)
  tab <- do.call(rbind, lapply(names(sets), function(term) {
    members <- intersect(sets[[term]], universe)
    n <- length(members)
    if (!n) return(NULL)
    hits <- length(intersect(genes, members))
    data.frame(term = term, count = hits,
               enrichment = hits * length(universe) / (n * length(genes)),
               p_value = phyper(hits - 1, n, length(universe) - n, length(genes),
                                lower.tail = FALSE))
  }))
  if (!nrow(tab)) stop("No annotated terms in the universe.")
  tab$padj <- p.adjust(tab$p_value, "BH")
  tab
}
