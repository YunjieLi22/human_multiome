source("common.R")
epithelial <- c("RMC1", "RMC2", "MC", "ISC/IDC", "KOC", "MSDC", "SDC", "HC", "OSC/HeC", "RC")

specific_genes <- function(path, direction) {
  d <- read.delim(path, colClasses = "character")
  if (direction == "up") {
    # Preserve the complete-row filter in the upregulated notebook.
    d[] <- lapply(d, function(v) replace(v, grepl("^ENSG[0-9]+$", v), NA_character_))
    d <- d[complete.cases(d), , drop = FALSE]
  } else {
    d <- d[, 1:10, drop = FALSE]
    d[] <- lapply(d, trimws)
  }
  names(d) <- sub("^[I]SC[.]IDC$", "ISC/IDC", names(d))
  names(d) <- sub("^OSC[.]HeC$", "OSC/HeC", names(d))
  stopifnot(all(epithelial %in% names(d)))
  sets <- lapply(d, function(v) unique(v[!is.na(v) & nzchar(v)]))
  # A single membership across the input sets defines a specific gene.
  counts <- table(unlist(sets, use.names = FALSE))
  single <- names(counts)[counts == 1]
  do.call(rbind, lapply(epithelial, function(ct) {
    genes <- intersect(sets[[ct]], single)
    data.frame(gene = genes, celltype = rep(ct, length(genes)))
  }))
}

up <- specific_genes("data/UP-gene.txt", "up")
down <- specific_genes("data/Down DEGs.txt", "down")
write.csv(up, "results/S3J_up.csv", row.names = FALSE)
write.csv(down, "results/S3J_down.csv", row.names = FALSE)
