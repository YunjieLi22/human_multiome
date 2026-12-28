# Figure S1G-H | Integrate two Seurat objects for the embedding and calculate group correlations separately.
# Aggregate scaled integrated profiles by platform and cell type before gene-wise scaling.
# Inputs: two Seurat RDS files under the sibling cochlea_combine/Edata directory.
# Outputs: harmony_umap_raster.pdf and cor_inter.pdf in this directory.
# Run from any working directory with Rscript figures_g_h_complete.R.
# Required packages: Seurat, ggplot2, patchwork, corrplot, RColorBrewer.
# Figure S1G uses Seurat v5 layer integration with Harmony.
# Figure S1H shows Spearman correlations of aggregated expression profiles.
# Source objects must contain the RNA assay and the maintype_final metadata column.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(corrplot)
  library(RColorBrewer)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
project_dir <- file.path(script_dir, "..", "..", "cochlea_combine")
snrna_file <- file.path(project_dir, "Edata", "multi", "all_combine_new.rds")
scrna_file <- file.path(project_dir, "Edata", "scRNA", "scRNA_combine_filter.rds")

snrna_source <- readRDS(snrna_file)
scrna_source <- readRDS(scrna_file)

cell_colors <- c(
  "#3b9349", "#fffc5c", "#245f6f", "#966c5e", "#e38bc8", "#50bdd1",
  "#b358f1", "#d64a3d", "#bfc678", "#e4e9e5", "#f3b643"
)
names(cell_colors) <- c(
  "Hair_cell", "Endothelial_cell", "Pericyte", "Macrophage", "Melanocyte",
  "Neuron", "Roof_cell", "Glial_cell", "Mitotic Fib", "Fibroblast", "Floor_cell"
)

plot_theme <- theme_classic(base_size = 6) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.border = element_blank(),
    plot.title = element_blank(),
    legend.position = "none"
  )

# Figure G: preprocess both datasets, integrate with Harmony, and draw four UMAP panels.
snrna_harmony <- DietSeurat(
  snrna_source,
  assays = "RNA",
  dimreducs = NULL,
  graphs = NULL
)
scrna_harmony <- DietSeurat(
  scrna_source,
  assays = "RNA",
  dimreducs = NULL,
  graphs = NULL
)
DefaultAssay(snrna_harmony) <- "RNA"
DefaultAssay(scrna_harmony) <- "RNA"
snrna_harmony$dataset_type <- "snRNA"
scrna_harmony$dataset_type <- "scRNA"

combined_harmony <- merge(
  x = snrna_harmony,
  y = scrna_harmony,
  add.cell.ids = c("snRNA", "scRNA"),
  merge.data = FALSE,
  project = "sn_scRNA"
)
rm(snrna_harmony, scrna_harmony)
DefaultAssay(combined_harmony) <- "RNA"
combined_harmony$type <- paste(
  combined_harmony$dataset_type,
  combined_harmony$batch
)
combined_harmony <- JoinLayers(combined_harmony, assay = "RNA")
combined_harmony[["RNA"]] <- split(
  combined_harmony[["RNA"]],
  f = combined_harmony$type
)

combined_harmony <- NormalizeData(
  combined_harmony,
  assay = "RNA",
  verbose = FALSE
)
combined_harmony <- FindVariableFeatures(
  combined_harmony,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)
combined_harmony <- ScaleData(
  combined_harmony,
  assay = "RNA",
  features = VariableFeatures(combined_harmony),
  verbose = FALSE
)
combined_harmony <- RunPCA(
  combined_harmony,
  assay = "RNA",
  features = VariableFeatures(combined_harmony),
  npcs = 30,
  verbose = FALSE
)
combined_harmony <- IntegrateLayers(
  object = combined_harmony,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  verbose = FALSE
)
combined_harmony <- FindNeighbors(
  combined_harmony,
  reduction = "harmony",
  dims = 1:30
)
combined_harmony <- RunUMAP(
  combined_harmony,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap.harmony"
)

p1 <- DimPlot(
  combined_harmony,
  reduction = "umap.harmony",
  group.by = "maintype_final",
  cols = cell_colors,
  label = TRUE,
  raster = TRUE
) + plot_theme
p2 <- DimPlot(
  combined_harmony,
  reduction = "umap.harmony",
  group.by = "dataset_type",
  label = TRUE,
  raster = TRUE
) + plot_theme

Idents(combined_harmony) <- combined_harmony$dataset_type
snrna_cells <- subset(combined_harmony, idents = "snRNA")
scrna_cells <- subset(combined_harmony, idents = "scRNA")
p3 <- DimPlot(
  snrna_cells,
  reduction = "umap.harmony",
  group.by = "maintype_final",
  cols = cell_colors,
  label = TRUE,
  raster = TRUE
) + plot_theme
p4 <- DimPlot(
  scrna_cells,
  reduction = "umap.harmony",
  group.by = "maintype_final",
  cols = cell_colors,
  label = TRUE,
  raster = TRUE
) + plot_theme

ggsave(
  file.path(script_dir, "harmony_umap_raster.pdf"),
  (p1 + p2) / (p3 + p4),
  width = 8,
  height = 8,
  units = "in"
)

rm(combined_harmony, snrna_cells, scrna_cells, p1, p2, p3, p4)
gc()

# Figure H:  average scaled expression, and correlation plot.
snrna_correlation <- DietSeurat(
  snrna_source,
  assays = "RNA",
  dimreducs = NULL,
  graphs = NULL
)
scrna_correlation <- DietSeurat(
  scrna_source,
  assays = "RNA",
  dimreducs = NULL,
  graphs = NULL
)
DefaultAssay(snrna_correlation) <- "RNA"
DefaultAssay(scrna_correlation) <- "RNA"

preprocess_rna <- function(object) {
  object <- NormalizeData(object, layer = "counts")
  object <- FindVariableFeatures(object, nfeatures = 3000)
  object <- ScaleData(object)
  object <- RunPCA(object)
  object
}

snrna_correlation <- preprocess_rna(snrna_correlation)
scrna_correlation <- preprocess_rna(scrna_correlation)
snrna_correlation$type <- "snRNA"
scrna_correlation$type <- "scRNA"

integration_features <- SelectIntegrationFeatures(
  object.list = list(snrna_correlation, scrna_correlation)
)
integration_anchors <- FindIntegrationAnchors(
  object.list = list(snrna_correlation, scrna_correlation),
  anchor.features = integration_features,
  reduction = "cca",
  normalization.method = "LogNormalize",
  dims = 1:30
)
combined_correlation <- IntegrateData(
  anchorset = integration_anchors,
  dims = 1:30,
  new.assay.name = "integrated",
  features.to.integrate = integration_features
)
DefaultAssay(combined_correlation) <- "integrated"
VariableFeatures(combined_correlation) <- integration_features
combined_correlation <- ScaleData(
  combined_correlation,
  assay = "integrated",
  features = integration_features
)

combined_correlation$merged_clusters <- paste(
  combined_correlation$type,
  combined_correlation$maintype_final,
  sep = "_"
)
average_expression <- AggregateExpression(
  combined_correlation,
  assays = "integrated",
  slot = "scale.data",
  group.by = "merged_clusters",
  return.seurat = FALSE
)$integrated
scaled_expression <- t(
  scale(t(average_expression), scale = TRUE, center = TRUE)
)
cell_correlation <- cor(as.matrix(scaled_expression), method = "spearman")

pdf(file.path(script_dir, "cor_inter.pdf"), width = 10, height = 8)
corrplot(
  cell_correlation,
  method = "circle",
  order = "hclust",
  hclust.method = "ward.D",
  type = "full",
  addrect = 6,
  col = rev(brewer.pal(n = 8, name = "RdYlBu")),
  tl.col = "black",
  tl.cex = 0.8,
  tl.srt = 45,
  cl.pos = "r",
  cl.cex = 0.8,
  mar = c(3, 0, 2, 0)
)

ordered_cells <- colnames(cell_correlation)[
  corrplot::corrMatOrder(
    cell_correlation,
    order = "hclust",
    hclust.method = "ward.D"
  )
]
dataset_colors <- ifelse(
  grepl("^scRNA-", ordered_cells),
  "#FF8078",
  "#00C6C8"
)
cell_count <- ncol(cell_correlation)

par(xpd = NA)
rect(
  xleft = (1:cell_count) - 0.5,
  ybottom = cell_count + 0.55,
  xright = (1:cell_count) + 0.5,
  ytop = cell_count + 0.85,
  col = dataset_colors,
  border = NA
)
rect(
  xleft = 0.1,
  ybottom = cell_count:1 - 0.5,
  xright = 0.4,
  ytop = cell_count:1 + 0.5,
  col = dataset_colors,
  border = NA
)
par(xpd = FALSE)
legend(
  "bottom",
  legend = c("scRNA-seq", "snRNA-seq"),
  fill = c("#FF8078", "#00C6C8"),
  horiz = TRUE,
  bty = "n",
  xpd = NA,
  inset = c(0, -0.1),
  cex = 0.5
)
dev.off()

rm(
  snrna_source, scrna_source, snrna_correlation, scrna_correlation,
  integration_anchors, combined_correlation
)
gc()
