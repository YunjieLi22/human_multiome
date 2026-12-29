# Preserve the three gene blocks in the original display order.
gene_blocks <- list(
  c(
    "MGP", "APP", "ITM2B", "NEDD4L", "COL27A1", "STARD13",
    "CNTN3", "PLXNA4", "SOX6", "PRKG1", "TGFB2", "SLC44A3",
    "COL9A1", "CADM2", "TRDN-AS1", "NTRK3", "LINC01482"
  ),
  c(
    "GALNT10", "LAMB1", "SHISA9", "ADD3", "OSBPL10", "TSPAN15",
    "GCNT1", "LLGL2", "PART1", "ARHGAP8", "MTSS1", "TOX",
    "VAV3", "ANXA3", "NFIX", "ZNF521", "PLXDC2", "RASSF6",
    "COBLL1", "CPQ", "PCGF5", "TMEM117", "FAM107A", "CLDN14",
    "CPXM2", "GOLPH3", "KIF5C", "GHR", "MCTP1", "DEPTOR",
    "GAS1RR", "MAPT", "SLC15A2", "SLIT3", "ELF5"
  ),
  c(
    "S100B", "ETV6", "CACNA2D3", "CDH2", "ADAMTSL1", "MID1",
    "TNS3", "SMOC2", "PPP2R2C", "TRDN", "CLCA2", "VEPH1",
    "SLC24A3", "SLC30A10"
  )
)

scale_expression <- function(mat) {
  genes <- unlist(gene_blocks, use.names = FALSE)
  missing <- setdiff(genes, rownames(mat))
  if (length(missing)) warning("Missing genes: ", paste(missing, collapse = ", "))
  mat <- mat[genes[genes %in% rownames(mat)], c("con", "NFIB"), drop = FALSE]
  if (!nrow(mat)) stop("No panel genes were found.")
  # Retain the source reference column for scaling only.
  z <- t(scale(t(cbind(mat, ref = rep(0.001, nrow(mat))))))
  list(average = mat, scaled = z[, c("con", "NFIB"), drop = FALSE])
}

organoid_expression <- function(query) {
  targets <- c("NFIB_ISC/IDC", "NFIB_KOC", "con_ISC/IDC", "con_KOC")
  ids <- colnames(query)[query$batch_celltype %in% targets]
  if (!length(ids)) stop("No mapped ISC/IDC or KOC cells.")
  selected <- subset(query, cells = ids)
  if (!setequal(as.character(selected$group), c("con", "NFIB"))) stop("Both conditions are required.")
  avg <- AverageExpression(selected, assays = "RNA", features = unlist(gene_blocks),
                           group.by = "group", layer = "data", verbose = FALSE)
  scale_expression(as.matrix(avg$RNA))
}
