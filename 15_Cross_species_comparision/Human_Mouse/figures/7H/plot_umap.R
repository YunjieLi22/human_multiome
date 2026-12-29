library(Seurat)
library(ggplot2)
library(patchwork)
source("analysis/00_cell_types.R")

atlas <- readRDS("results/7H_atlas.rds")
set.seed(42)
species <- DimPlot(atlas, group.by = "dataset", reduction = "umap",
                   cols = c(Human = "#DC050C", Mouse = "#7BAFDE"))
types <- DimPlot(atlas, group.by = "celltype2", reduction = "umap",
                 cols = celltype_color, label = TRUE)
ggsave("results/7H.pdf", species | types, width = 15, height = 6)
