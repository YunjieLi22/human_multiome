source("common.R")
library(CytoTRACE2)
x <- load_final()
ct <- cytotrace2(x, is_seurat = TRUE, slot_type = "counts", species = "human", seed = 1234)
stopifnot(setequal(colnames(x), colnames(ct)))
scores <- ct[[]][colnames(x), c("CytoTRACE2_Score", "CytoTRACE2_Potency"), drop = FALSE]
write.csv(data.frame(barcode = colnames(x), scores), "results/cytotrace.csv", row.names = FALSE)
saveRDS(ct, "results/dchc_cytotrace.rds")
