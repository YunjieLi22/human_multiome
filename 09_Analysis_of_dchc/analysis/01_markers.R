source("common.R")
x <- load_final()
y <- as.character(x$newtype_final)
x$comparison <- y
x$comparison[y %in% c("IPhC_IBC", "IPC")] <- "IPhC/IBC"
x$comparison[y %in% c("OPC", "DC")] <- "PC/DC"
Idents(x) <- "comparison"

compare <- function(object, panel, positive, negative) {
  stopifnot(all(c(positive, negative) %in% levels(object)))
  d <- FindMarkers(object, ident.1 = positive, ident.2 = negative, logfc.threshold = 0.25)
  d$gene <- rownames(d)
  d$score <- d$avg_log2FC * ifelse(d$avg_log2FC > 0, d$pct.1, d$pct.2)
  d <- d[order(-d$score), ]
  write.csv(d, sprintf("results/markers/%s_all.csv", panel), row.names = FALSE)
  keep <- subset(d, p_val_adj < 0.05 & abs(avg_log2FC) > 0.58)
  write.csv(keep, sprintf("results/markers/%s_filtered.csv", panel), row.names = FALSE)
}
compare(subset(x, cells = colnames(x)[x$stage == "11"]), "4D", "Medial_Pro", "Lateral_Pro")
compare(x, "S5D", "IPhC/IBC", "PC/DC")
compare(x, "S5E", "IHC", "OHC")
