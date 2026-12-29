# Optional marker review within the two broad supporting-cell populations.
source("common.R")
x <- readRDS("results/multiVI/dchc_all/clustered.rds")
groups <- list(PC_DC = "PC_DC", IPhC_IBC = "IPhC_IBC")
for (name in names(groups)) {
  cells <- colnames(x)[x$newtype %in% groups[[name]]]
  if (!length(cells)) next
  y <- subset(x, cells = cells)
  Idents(y) <- "multivi_cluster"
  if (length(unique(Idents(y))) < 2) {
    warning("Only one joint cluster in ", name)
    next
  }
  d <- FindAllMarkers(y, assay = "RNA", only.pos = TRUE, min.pct = 0.25,
                      logfc.threshold = 0.25)
  write.csv(d, file.path("results/markers", paste0(name, "_within.csv")), row.names = FALSE)
}
