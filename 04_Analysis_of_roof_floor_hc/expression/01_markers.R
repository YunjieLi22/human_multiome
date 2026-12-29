library(Seurat)
library(Signac)
library(dplyr)
source("common.R")

reh <- readRDS("results/reh_multiome.rds")
DefaultAssay(reh) <- "RNA"
Idents(reh) <- "subtype"
markers <- FindAllMarkers(reh, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
deg <- markers %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0.58) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), p_val_adj, .by_group = TRUE)
write.csv(markers, "results/reh_multiome_all_markers.csv", row.names = FALSE)
write.csv(deg, "results/reh_multiome_DEG.csv", row.names = FALSE)
