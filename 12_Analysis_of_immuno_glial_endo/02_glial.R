# Figure S8 | Prepare panels J-M from four glial groups using the Harmony embedding.
# Figure S8: Glial UMAP, proportions, markers and panel plots.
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
  glial = c(Glial_1 = "#f36f60", Glial_2 = "#1CE6FF",
            Glial_3 = "#927D85", Glial_4 = "#a7bfc8"),
  endo = c(Endothelial_0 = "#FDE7E4", Endothelial_1 = "#FF136F",
           Endothelial_2 = "#84A59D", Endothelial_4 = "#4B27A2")
)

# umap --------------------------------------------------------------------

obj <- readRDS(file.path(Sys.getenv("COCHLEA_ENDO_WORKDIR"), "mapped_integrated_all_ages", "glial_mapped_integrated.rds"))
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

# Pool the two PLP1+ clusters before computing any panel summaries.
subtype_palette <- subtype_cols[["glial"]]
groups <- names(subtype_palette)
subtype_labels <- c(Glial_1 = "PLP1+ GC", Glial_2 = "GRIK1+ GC",
                    Glial_3 = "Mitotic GC", Glial_4 = "EYA4+ GC")
obj$merge_type_original <- m$merge_type
merged <- as.character(m$merge_type)
merged[merged %in% "Glial_0"] <- "Glial_1"
obj$merge_type <- factor(merged, levels = groups)
Idents(obj) <- "merge_type"
stopifnot(
  !anyNA(obj$modality_plot),
  !anyNA(obj$age_plot),
  !anyNA(obj$merge_type),
  setequal(as.character(obj$merge_type), groups)
)

reduction_use <- "harmony.layers"
dims_use <- seq_len(min(30L, ncol(Embeddings(obj, reduction_use))))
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

saveRDS(obj, file = "glial_fina.rds")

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
ggsave("./figures/umap/glial.pdf", plot = p_subtype, width = 2, height = 2)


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
    subtype_use = factor(merge_type, levels = groups)
  )

p_s7b <- ggplot(prop_s7b, aes(x = age, y = percent, fill = subtype_use)) +
  geom_col(width = 0.9) +
  facet_wrap(~modality, nrow = 1) +
  scale_fill_manual(values = subtype_cols$glial) +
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

ggsave("./figures/glial_prop.pdf", plot = p_s7b, width = 1.7, height = 1.6)
write.csv(prop_s7b, "./figures/glial_prop.csv", row.names = FALSE)


# heatmap -----------------------------------------------------------------

library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Use the same four groups for marker testing and visualization.
labels_s8g <- unname(subtype_labels[groups])
cols_s8g <- subtype_palette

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
# Test the pooled PLP1+ group against the other identities after merging clusters.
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
colnames(avg) <- sub("^Glial-", "Glial_", colnames(avg))

mat_s8g <- scale(t(log1p(as.matrix(avg[genes, groups, drop = FALSE]))))
mat_s8g[!is.finite(mat_s8g)] <- 0
colnames(mat_s8g) <- make.unique(genes)

# Draw the marker heatmap
body_w <- ncol(mat_s8g) * 1.4
body_h <- nrow(mat_s8g) * 10.4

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

pdf("./figures/glial_heatmap.pdf",
    width = 7,
    height = 3)
draw(ht_s8g, heatmap_legend_side = "right")
dev.off()

write.csv(markers_s8g,
          "./figures/glial_DEG.csv",
          row.names = FALSE)
write.csv(top20_s8g,
          "./figures/glial_DEG_top20.csv",
          row.names = FALSE)

# dotplot -----------------------------------------------------------------

library(Seurat)
library(ggplot2)

# Map cluster IDs to display labels and colors
labels_s8e <- subtype_labels[groups]
groups_s8e <- groups
cols_s8e <- subtype_palette

# Order genes from top to bottom
genes_s8e <- c(
  "GFAP", "AQP4", "SLC1A2", "ALDH1L1",
  "MBP", "SOX10", "S100B", "MPZ"
)

# Set identities and prepare RNA expression
missing_groups <- setdiff(groups_s8e, obj$merge_type)
if (length(missing_groups)) {
  stop("Missing subtypes in the object - ", paste(missing_groups, collapse = ", "))
}

DefaultAssay(obj) <- "RNA"
Idents(obj) <- "merge_type"

if (inherits(obj[["RNA"]], "Assay5") &&
    any(startsWith(Layers(obj[["RNA"]]), "data."))) {
  obj <- JoinLayers(obj, assay = "RNA", layers = "data", new = "data")
}
if (!"data" %in% Layers(obj[["RNA"]])) {
  obj <- NormalizeData(obj, verbose = FALSE)
}

# Calculate scaled expression and detection percentages
genes_use <- intersect(genes_s8e, rownames(obj[["RNA"]]))
if (!length(genes_use)) stop("No genes matched. Check RNA row names.")

missing_genes <- setdiff(genes_s8e, genes_use)
if (length(missing_genes)) {
  message("Rows left blank for missing genes - ", paste(missing_genes, collapse = ", "))
}

df <- DotPlot(
  obj, assay = "RNA", features = genes_use, idents = groups_s8e,
  col.min = -1.25, col.max = 1.25
)$data

df$x <- match(as.character(df$id), groups_s8e)
df$y <- match(as.character(df$features.plot), rev(genes_s8e))

# Draw the vertical dot plot
n <- length(genes_s8e)
k <- length(groups_s8e)
x_pos <- seq_len(k)
grid_s8e <- expand.grid(x = x_pos, y = seq_len(n))
header_s8e <- data.frame(x = x_pos, y = n + 1, subtype = groups_s8e)

p_s8e <- ggplot(df, aes(x, y)) +
  geom_tile(
    data = grid_s8e, width = 1, height = 1,
    fill = "white", colour = "grey83", linewidth = 0.18
  ) +
  annotate(
    "rect", xmin = 0.5, xmax = k + 0.5, ymin = 0.5, ymax = n + 0.5,
    fill = NA, colour = "black", linewidth = 0.35
  ) +
  geom_point(
    aes(fill = avg.exp.scaled, size = pct.exp),
    shape = 21, colour = "black", stroke = 0.3
  ) +
  geom_point(
    data = header_s8e, aes(colour = subtype),
    size = 2.4, show.legend = FALSE
  ) +
  scale_colour_manual(values = cols_s8e) +
  scale_x_continuous(
    position = "top", breaks = x_pos, labels = unname(labels_s8e),
    limits = c(0.45, k + 0.55), expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = seq_len(n), labels = rev(genes_s8e),
    limits = c(0.45, n + 1.55), expand = c(0, 0)
  ) +
  scale_fill_gradientn(
    colours = c("#4575B4", "#ABD9E9", "#FFF5D5", "#FDAE61", "#D73027"),
    limits = c(-1.25, 1.25), breaks = seq(-1, 1, 0.5),
    name = "Average\nexpression",
    guide = guide_colorbar(order = 1, barwidth = grid::unit(2, "mm"))
  ) +
  scale_size_area(
    name = "Percentage", limits = c(0, 100),
    breaks = seq(0, 80, 20), max_size = 3.4,
    guide = guide_legend(order = 2, override.aes = list(fill = "white"))
  ) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 6) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x.top = element_text(angle = 45, hjust = 0, colour = "black"),
    axis.text.y = element_text(face = "italic", colour = "black"),
    legend.key.height = grid::unit(3.5, "mm")
  )


ggsave("./figures/glial_dotplot.pdf", p_s8e,
       width = 2.8, height = 3, units = "in")
