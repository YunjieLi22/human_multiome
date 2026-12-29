# Figure S8 | Prepare panels F-H from the endothelial RPCA embedding and RNA assay.
# Figure S8: Endothelial UMAP, proportions, markers and panel plots.
if (!nzchar(Sys.getenv("COCHLEA_ENDO_WORKDIR"))) stop("Set COCHLEA_ENDO_WORKDIR")
setwd(Sys.getenv("COCHLEA_ENDO_WORKDIR"))
dir.create("figures", recursive = TRUE, showWarnings = FALSE)
library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidydr)
library(readr)
library(viridis)
library(scCustomize)
library(pheatmap)
library(data.table)
library(Rsamtools)
library(harmony)
library(grid)
library(scCustomize)
library(future)
library(org.Hs.eg.db)
plan(sequential)
options(future.globals.maxSize = 160 * 1024^3)

subtype_cols <- list(
  immunocyte = c(Immunocyte_1 = "#301C50", Immunocyte_2 = "#F1FFE2",
                 Immunocyte_3 = "#ED96BD", Immunocyte_4 = "#076291"),
  glial = c(Glial_0 = "#f36f60", Glial_1 = "#FF8C00", Glial_2 = "#1CE6FF",
            Glial_3 = "#927D85", Glial_4 = "#a7bfc8"),
  endo = c(Endothelial_0 = "#FDE7E4", Endothelial_1 = "#FF136F",
           Endothelial_2 = "#84A59D", Endothelial_4 = "#4B27A2")
)

# umap --------------------------------------------------------------------

obj <- readRDS(file.path(Sys.getenv("COCHLEA_ENDO_WORKDIR"), "mapped_integrated_all_ages", "endo_mapped_integrated.rds"))
m <- obj[[]]
stopifnot(
  all(c("type", "batch", "age", "merge_type") %in% colnames(m)),
  !anyNA(m$batch)
)

obj$modality_plot <- factor(as.character(m$type), levels = c("scRNA", "snRNA"),
                            labels = c("scRNA-seq", "Multiome"))

v3_batches <- c(
  "pcw11", "pcw14", "pcw16",
  "PCW11_1", "PCW11_2",
  "PCW14_1", "PCW14_2",
  "PCW16_1", "PCW16_2"
)
obj$version_plot <- factor(
  ifelse(m$batch %in% v3_batches, "V3", "V4"),
  levels = c("V3", "V4")
)

age <- tolower(trimws(as.character(m$age)))
age[age == "pcw17"] <- "pcw16"
obj$age_plot <- factor(age, levels = c("pcw11", "pcw14", "pcw16"))

subtype_palette <- subtype_cols[["endo"]]
stopifnot(
  !anyNA(obj$modality_plot),
  !anyNA(obj$age_plot),
  !anyNA(obj$merge_type),
  all(obj$merge_type %in% names(subtype_palette))
)

# "integrated.rpca" "integrated.cca"  "harmony.layers" 
reduction_use <- "integrated.rpca"
dims_use <- seq_len(min(13L, ncol(Embeddings(obj, reduction_use))))
umap_name <- paste0("umap.", reduction_use)

obj <- RunUMAP(
  obj, reduction = reduction_use, dims = dims_use,
  reduction.name = umap_name, seed.use = 123
)

DimPlot(
  obj, reduction = umap_name,
  group.by = c("modality_plot", "version_plot", "age_plot", "merge_type"),
  label = TRUE,raster=F,label.size = 2
)& theme(
  axis.line = element_blank(),
  axis.ticks = element_blank(),
  axis.text = element_blank(),
  axis.title = element_blank(),
  panel.border = element_blank(),
  plot.title = element_blank(),
  legend.position = "none",
  plot.margin = margin(0, 0, 0, 0, unit = "mm")
)

saveRDS(obj, file = "endo_fina.rds")

dir.create("./figures/umap", recursive = TRUE, showWarnings = FALSE)
p_subtype <- DimPlot(
  obj, reduction = umap_name, group.by = "merge_type",
  cols = subtype_palette, label = FALSE, raster = FALSE
) +
  NoLegend() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.border = element_blank(),
    plot.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, unit = "mm")
  )
p_subtype
ggsave("./figures/umap/endo.pdf", plot = p_subtype, width = 2, height = 2)


# Cell proportions



# c("modality_plot", "version_plot", "age_plot", "merge_type"),


meta_s7b <- obj[[]]
prop_s7b <- meta_s7b %>%
  dplyr::count(modality_plot, age_plot, merge_type, name = "n_cells") %>%
  dplyr::group_by(modality_plot, age_plot) %>%
  dplyr::mutate(percent = 100 * n_cells / sum(n_cells)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    age = factor(age_plot, c("pcw11", "pcw14", "pcw16"),
                 labels = c("11 PCW", "14 PCW", "16 PCW")),
    modality = factor(modality_plot, c("Multiome", "scRNA-seq"),
                      labels = c("multiome", "scRNA-seq")),
    subtype_use = factor(merge_type, levels = names(table(meta_s7b$merge_type)))
  )

p_s7b <- ggplot(prop_s7b, aes(x = age, y = percent, fill = subtype_use)) +
  geom_col(width = 0.9) +
  facet_wrap(~modality, nrow = 1) +
  scale_fill_manual(values = subtype_cols$endo) +
  scale_y_continuous(
    breaks = seq(0, 100, 25),
    expand = expansion(add = c(3, 4))
  ) +
  labs(x = NULL, y = "Proportion (%)") +
  theme_classic(base_size = 6) +
  theme(
    legend.position = "none",
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.border = element_rect(colour = "grey50", fill = NA, linewidth = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave("./figures/endo_prop.pdf", plot = p_s7b, width = 1.7, height = 1.6)
write.csv(prop_s7b, "./figures/endo_prop.csv", row.names = FALSE)


# heatmap -----------------------------------------------------------------

library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Set subtype order, labels and colors
groups <- c("Endothelial_0", "Endothelial_1",
            "Endothelial_2", "Endothelial_4")

obj$merge_type <- factor(obj$merge_type, levels = groups)
Idents(obj) <- "merge_type"

labels_s8g <- c("SPARCL1+ EnC", "TRPM3+ EnC", "Mitotic EnC", "EGF+ EnC")

cols_s8g <- setNames(
  c("#FCE7E4", "#FE146D", "#84A59E", "#4B27A1"),
  groups
)

# Prepare the RNA expression layer
DefaultAssay(obj) <- "RNA"

if (inherits(obj[["RNA"]], "Assay5") &&
    any(startsWith(Layers(obj[["RNA"]]), "data."))) {
  obj <- JoinLayers(obj, assay = "RNA", layers = "data", new = "data")
}
if (!"data" %in% Layers(obj[["RNA"]])) {
  obj <- NormalizeData(obj, verbose = FALSE)
}

# Keep the first 20 markers per cluster in FindAllMarkers order
# Select markers on RNA expression rather than on the integrated coordinates.
markers_s8g <- FindAllMarkers(
  obj,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = log2(1.5),
  return.thresh = 0.05
)

top20_s8g <- markers_s8g %>%
  mutate(cluster = factor(cluster, levels = groups)) %>%
  group_by(cluster) %>%
  slice_head(n = 20) %>%
  ungroup() %>%
  arrange(cluster)  # Preserve marker order within each cluster

genes <- as.character(top20_s8g$gene)


# Standardize subtype means for each gene
avg <- AverageExpression(
  obj, assays = "RNA", features = unique(genes),
  group.by = "merge_type", layer = "data", verbose = FALSE
)$RNA

# Seurat may replace underscores with hyphens
colnames(avg) <- sub("^Endothelial-", "Endothelial_", colnames(avg))

mat_s8g <- scale(t(log1p(as.matrix(avg[genes, groups, drop = FALSE]))))
mat_s8g[!is.finite(mat_s8g)] <- 0
colnames(mat_s8g) <- make.unique(genes)

# Draw the marker heatmap
body_w <- ncol(mat_s8g) * 1.7
body_h <- nrow(mat_s8g) * 13

ht_s8g <- Heatmap(
  mat_s8g,
  name = "expression",
  col = colorRamp2(
    c(-2, -1, 0, 1, 2),
    c("#2269AD",  "#D1E5F0","white", "#F9CBB1",  "#9D1126")
  ),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  width = unit(body_w, "mm"),
  height = unit(body_h, "mm"),
  border_gp = gpar(col = "#333333", lwd = 0.5),
  use_raster = FALSE,
  row_labels = labels_s8g,
  row_names_side = "left",
  row_names_rot = -40,
  row_names_gp = gpar(fontsize = 5),
  left_annotation = rowAnnotation(
    Subtype = groups,
    col = list(Subtype = cols_s8g),
    simple_anno_size = unit(3, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE
  ),
  column_labels = genes,
  column_names_rot = 78,
  column_names_gp = gpar(fontsize = 5),
  heatmap_legend_param = list(
    title = "expression",
    at = -2:2,
    title_gp = gpar(fontsize = 5, fontface = "plain"),
    labels_gp = gpar(fontsize = 5),
    grid_width = unit(2, "mm"),
    legend_height = unit(19, "mm")
  )
)

pdf(file.path("figures", "endo_heatmap.pdf"),
    width = 7,
    height = 3)
draw(ht_s8g, heatmap_legend_side = "right")
dev.off()

write.csv(markers_s8g,
          "./figures/endo_DEG.csv",
          row.names = FALSE)
write.csv(top20_s8g,
          "./figures/endo_DEG_top20.csv",
          row.names = FALSE)
