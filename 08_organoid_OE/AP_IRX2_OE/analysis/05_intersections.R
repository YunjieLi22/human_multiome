read_genes <- function(path) {
  x <- trimws(readLines(path, warn = FALSE))
  unique(x[nzchar(x)])
}

# Each bit denotes membership in SCENIC+, organoid upregulated genes and in vivo HC DEGs.
intersection_sets <- function(scenic, up, hc) {
  sets <- list(scenic, up, hc)
  stopifnot(all(lengths(sets) > 0))
  genes <- sort(unique(unlist(sets)))
  code <- do.call(paste0, lapply(sets, function(x) as.integer(genes %in% x)))
  split(genes, factor(code, levels = c("001", "010", "100", "011", "101", "111", "110")))
}

highlighted <- c("011", "111", "110")
heatmap_blocks <- function(sets, order_file = NULL) {
  blocks <- sets[highlighted]
  if (any(!lengths(blocks))) stop("Check the three highlighted intersections.")
  if (!is.null(order_file)) {
    genes <- read_genes(order_file)
    if (!setequal(genes, unlist(blocks))) stop("Gene order must cover the highlighted union.")
    blocks <- lapply(blocks, function(b) genes[genes %in% b])
  }
  blocks
}
