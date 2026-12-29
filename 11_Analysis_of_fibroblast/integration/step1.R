# Mesenchymal analysis | Map mesenchymal cells and explore subtype markers, functional enrichment and embeddings.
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
plan(multisession, workers = 4)
options(future.globals.maxSize = 160 * 1024^3)

sc <- readRDS("./data/scRNA_combine_filter.rds")
sc <- subset(sc, subset = maintype_final == "Fibroblast")



# Transfer labels to single-modality cells


sc_mapped <- list()

for (w in c(11, 14, 16)) {
  
  age_name <- paste0("pcw", w)
  message("Mapping ", age_name)
  
  sc_age <- subset(sc, subset = age == age_name)
  sn <- readRDS(paste0("./data/mesenchymal_", w, ".rds"))
  
  DefaultAssay(sn) <- "RNA"
  DefaultAssay(sc_age) <- "RNA"
  
  sc_age <- NormalizeData(sc_age)
  
  anchors <- FindTransferAnchors(
    reference = sn,
    query = sc_age,
    reference.assay = "RNA",
    query.assay = "RNA",
    normalization.method = "LogNormalize",
    reference.reduction = "pca",
    dims = 1:30
  )
  
  predictions <- TransferData(
    anchorset = anchors,
    refdata = sn$subtype,
    dims = 1:30
  )
  
  sc_age <- AddMetaData(sc_age, metadata = predictions)
  
  sc_mapped[[age_name]] <- sc_age
}



# Prepare integration inputs


# Gather RNA profiles across three ages
data_list <- list()

for (w in c(11, 14, 16)) {
  
  age_name <- paste0("pcw", w)
  message("Preparing integration for ", age_name)
  
  sn <- readRDS(paste0("./data/mesenchymal_", w, ".rds"))
  sc_age <- sc_mapped[[age_name]]
  
  # Use original multiome labels and transferred RNA labels
  sn$subtype_use <- as.character(sn$subtype)
  sc_age$subtype_use <- as.character(sc_age$predicted.id)
  
  pair <- list(multiome = sn, scRNA = sc_age)
  
  for (source_name in names(pair)) {
    
    obj <- pair[[source_name]]
    DefaultAssay(obj) <- "RNA"
    
    # Join split RNA layers
    if (inherits(obj[["RNA"]], "Assay5")) {
      obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
    }
    
    obj$age <- age_name
    obj$modality <- source_name
    obj$dataset <- paste(source_name, age_name, sep = "_")
    obj$barcode_original <- colnames(obj)
    
    # Keep RNA counts and cell metadata
    data_list[[paste(source_name, age_name, sep = "_")]] <-
      CreateSeuratObject(
        counts = GetAssayData(obj, assay = "RNA", layer = "counts"),
        meta.data = obj[[]]
      )
  }
}

# Prefix cell names before merging six objects
combined <- merge(
  x = data_list[[1]],
  y = data_list[-1],
  add.cell.ids = names(data_list),
  merge.data = FALSE,
  merge.dr = FALSE
)

DefaultAssay(combined) <- "RNA"

if (inherits(combined[["RNA"]], "Assay5")) {
  combined <- JoinLayers(combined, assay = "RNA")
}

# Summarize cell counts by age and source
table(combined$age, combined$modality)

# Normalize, select variable genes and run PCA
set.seed(123)

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 3000)
combined <- ScaleData(combined, features = VariableFeatures(combined))
combined <- RunPCA(combined, npcs = 30)


# 3. Harmony-------------------------------------------------------------------------


# Correct for modality and age with Harmony
v3_samples <- c(
  "pcw11", "pcw14", "pcw16",
  "PCW11_1a", "PCW11_1b",
  "PCW14_1a", "PCW14_1b",
  "PCW16_1a", "PCW16_1b"
)

combined$library_version <- ifelse(
  combined$sample %in% v3_samples, "V3", "V4"
)

print(table(combined$sample, combined$library_version))

combined <- RunHarmony(
  object = combined,
  group.by.vars = c("modality", "age", "library_version"),
  dims.use = 1:30
)

combined <- RunHarmony(
  object = combined,
  group.by.vars = c("sample"),
  dims.use = 1:30
)

# Compute UMAP and clusters from Harmony coordinates
combined <- RunUMAP(
  combined,
  reduction = "harmony",
  dims = 1:30
)



# Inspect integration
DimPlot(combined, reduction = "umap", group.by = "age",raster=T)
DimPlot(combined, reduction = "umap", group.by = "modality",raster=T)+NoLegend()
DimPlot(combined, reduction = "umap", group.by = "library_version",raster=T)
DimPlot(combined, reduction = "umap", group.by = "subtype_use",
        label = TRUE,raster=T)+NoLegend()
DimPlot(combined, reduction = "umap", group.by = "sample",
        label = TRUE)

# Compare sources within each age
DimPlot(combined, reduction = "umap",
        group.by = "library_version", split.by = "modality")

# Integrate layers
obj <- combined
DefaultAssay(obj) <- "RNA"

obj$integration_batch <- obj$sample


obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$integration_batch)

set.seed(123)
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = 3000)
features_use <- VariableFeatures(obj)
obj <- ScaleData(obj, features = features_use)
obj <- RunPCA(obj, features = features_use, npcs = 30)


obj <- IntegrateLayers(
  object = obj, method = RPCAIntegration,
  orig.reduction = "pca", new.reduction = "integrated.rpca",
  features = features_use, dims = 1:30
)

obj <- IntegrateLayers(
  object = obj, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony.layers"
)

obj <- IntegrateLayers(
  object = obj, method = CCAIntegration,
  orig.reduction = "pca", new.reduction = "integrated.cca",
  features = features_use, dims = 1:30
)

# obj <- IntegrateLayers(
#   object = obj, method = SeuratWrappers::FastMNNIntegration,
#   new.reduction = "integrated.mnn",
#   features = features_use, d = 30
# )


# integrated.rpca  harmony.layers  integrated.cca
reduction_use <- "integrated.rpca"
umap_name <- paste0("umap.", reduction_use)

obj <- RunUMAP(
  obj, reduction = reduction_use, dims = 1:30,
  reduction.name = umap_name, seed.use = 123
)

saveRDS(obj, file = "alldata.rds")
# Plot UMAP

cluster_levels <- paste0("Mesenchymal_", 0:8)

cols2 <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  cluster_levels
)
DimPlot(
  obj, reduction = umap_name,
  group.by = c("modality", "age", "library_version", "subtype_use"),
  label = TRUE,raster=T
)

pdf("./figure5/a.pdf",height = 2,width = 2)
DimPlot(
  obj, reduction = "umap.integrated.rpca",
  group.by = c( "subtype_use"),
  cols = cols2,
  label = F,raster=T
)+NoLegend()+
theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.border = element_blank(),
    plot.title =element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, unit = "mm")
  )
dev.off()

pdf("./figures7/a_scRNA.pdf",height = 2,width = 2)
DimPlot(
  subset(obj, subset = modality == "scRNA"),
  reduction = "umap.integrated.rpca",
  group.by = c( "subtype_use"),
  cols = cols2,
  label = F,raster=T
)+NoLegend()+
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.border = element_blank(),
    plot.title =element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, unit = "mm")
  )
dev.off()


# Plot cell proportions

# Figure S7B fibroblast proportions
meta_s7b <- obj[[]]
stopifnot(all(meta_s7b$subtype_use %in% cluster_levels))

prop_s7b <- meta_s7b %>%
  dplyr::count(modality, age, subtype_use, name = "n_cells") %>%
  dplyr::group_by(modality, age) %>%
  dplyr::mutate(percent = 100 * n_cells / sum(n_cells)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    age = factor(age, c("pcw11", "pcw14", "pcw16"),
                 labels = c("11 PCW", "14 PCW", "16 PCW")),
    modality = factor(modality, c("multiome", "scRNA"),
                      labels = c("multiome", "scRNA-seq")),
    subtype_use = factor(subtype_use, levels = cluster_levels)
  )

p_s7b <- ggplot(prop_s7b, aes(x = age, y = percent, fill = subtype_use)) +
  geom_col(width = 0.9) +
  facet_wrap(~modality, nrow = 1) +
  scale_fill_manual(values = cols2) +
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

ggsave("./figures7/b.pdf", plot = p_s7b, width = 1.7, height = 1.6)
write.csv(prop_s7b, "./figures7/prop_s7b.csv", row.names = FALSE)


# figure5b dotplot --------------------------------------------------------
obj <- readRDS("./alldata.rds")
obj5b <- obj
DefaultAssay(obj5b) <- "RNA"
obj5b[["RNA"]] <- JoinLayers(obj5b[["RNA"]], layers = "data")
cluster_levels <- paste0("Mesenchymal_", 0:8)
obj5b$subtype_use <- factor(obj5b$subtype_use, levels = cluster_levels)
stopifnot(!anyNA(obj5b$subtype_use))
Idents(obj5b) <- "subtype_use"

markers_5b <- FindAllMarkers(
  obj5b,
  assay = "RNA",
  slot = "data",
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = log2(1.5),
  verbose = TRUE
)
subtypes <- paste0("Mesenchymal_", 0:8)
subtype_cols <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  subtypes
)
top10 <- markers_5b |>
  filter(cluster %in% subtypes) |>
  mutate(cluster = factor(cluster, levels = subtypes)) |>
  distinct(cluster, gene, .keep_all = TRUE) |>
  group_by(cluster) |>
  slice_head(n = 10) |>
  ungroup() |>
  arrange(cluster)

write.csv(top10, "./figure5/dotplot5b.csv", row.names = FALSE)

genes <- unique(c(as.character(top10$gene), "GPC3"))

#genes <- unique(openxlsx::read.xlsx("./Table S11.xlsx")$gene_new)

dot_data <- DotPlot(
  obj5b,
  assay = "RNA",
  features = genes,
  group.by = "subtype_use",
  scale = TRUE,
  col.min = -2,
  col.max = 2
)$data

row_order <- intersect(rev(subtypes), as.character(dot_data$id))
avg_expr <- pct_expr <- matrix(
  NA_real_, nrow = length(row_order), ncol = length(genes),
  dimnames = list(row_order, genes)
)

in_panel <- as.character(dot_data$id) %in% row_order
dot_data <- dot_data[in_panel, , drop = FALSE]
idx <- cbind(match(dot_data$id, row_order),
             match(dot_data$features.plot, genes))
avg_expr[idx] <- dot_data$avg.exp.scaled
pct_expr[idx] <- dot_data$pct.exp / 100

expr_col <- circlize::colorRamp2(
  c(-2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2),
  c("#4575b4", "#74add1", "#abd9e9", "#e0f3f8",
    "#fee090", "#fdae61", "#f46d43", "#d73027")
)

marker_list <- c(
  "SERPINE2", "CREB5", "TNC", "NAV3",
  "CA10", "MAF", "LRRN1", "SGCD",
  "NCAM2", "LSAMP", "ADAM12", "TMEM163",
  "SPARCL1", "SPP1", "INPP4B", "CSMD1", "COL21A1",
  "NRG1", "FOXD1", "CALD1",
  "GAP43", "GPM6A", "SPON2", "NEBL",
  "THSD4", "FOXP2", "IGFBP2", "P4HA3",
  "COCH", "NDST4", "SLIT2", "ID4",
  "ALDH1A1", "GPC3", "COL5A2", "PCDH11Y"
)

# Keep existing labels and add supplementary annotations
# n_extra <- 1
# extra_genes <- top10 %>%
#   ungroup() %>%
#   filter(gene %in% genes, !gene %in% marker_list) %>%
#   distinct(cluster, gene) %>%
#   group_by(cluster) %>%
#   arrange(match(gene, genes), .by_group = TRUE) %>%
#   filter(
#     row_number() %in%
#       round(seq(1, n(), length.out = min(n_extra, n())))
#   ) %>%
#   ungroup() %>%
#   pull(gene)
# label_at <- sort(unique(c(
#   which(genes %in% marker_list),
#   which(genes %in% extra_genes)
# )))

label_at <- unique(which(genes %in% marker_list))
red_genes <- c("SERPINE2", "GPM6A", "THSD4", "NDST4", "GPC3")

bottom_labels <- if (length(label_at)) {
  HeatmapAnnotation(
    marker = anno_mark(
      at = label_at, labels = genes[label_at],
      which = "column", side = "bottom", labels_rot = 90,
      link_height = unit(3, "mm"),
      labels_gp = gpar(
        fontsize = 5, fontface = "italic",
        col = ifelse(genes[label_at] %in% red_genes, "#D73027", "black")
      )
    )
  )
} else NULL

radius_mm <- 0.7
library(circlize)

expr_col <- colorRamp2(
  c(-2, -1, 0, 0.5, 1, 2),
  c("#677B9E", "#8FC0B5", "#F2F5C2",
    "#F3C38D", "#D8716B", "#CD6467")
)
figure5b <- Heatmap(
  avg_expr,
  col = expr_col,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = FALSE, show_column_names = FALSE,
  show_heatmap_legend = FALSE,
  rect_gp = gpar(type = "none"),
  border = TRUE,
  width = unit(2.8, "in"), height = unit(1.2, "in"),
  left_annotation = rowAnnotation(
    subtype = factor(row_order, levels = subtypes),
    col = list(subtype = subtype_cols),
    show_annotation_name = FALSE, show_legend = FALSE,
    simple_anno_size = unit(3, "mm")
  ),
  bottom_annotation = bottom_labels,
  layer_fun = function(j, i, x, y, w, h, fill) {
    grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "#D0D0D0", lwd = 0.35))
    fraction <- pct_expr[cbind(i, j)]
    expr <- avg_expr[cbind(i, j)]
    keep <- which(is.finite(fraction) & fraction > 0 & is.finite(expr))
    if (length(keep)) {
      grid.circle(
        x[keep], y[keep],
        r = unit(radius_mm * sqrt(fraction[keep]), "mm"),
        gp = gpar(fill = expr_col(expr[keep]), col = "#333333", lwd = 0.45)
      )
    }
  }
)

pct_ticks <- c(0, 0.25, 0.5, 0.75, 1)
legends <- list(
  Legend(title = "Average\nExpression", col_fun = expr_col, at = -2:2,
         title_gp = gpar(fontsize = 6),
         labels_gp = gpar(fontsize = 5),
         grid_width = unit(2, "mm"),
         legend_height = unit(15, "mm"),
         title_gap = unit(1, "mm")),
  Legend(
    title = "Percent\nexpressed", at = pct_ticks,
    title_gp = gpar(fontsize = 6),
    labels_gp = gpar(fontsize = 5),
    grid_width = unit(2.5, "mm"),
    grid_height = unit(2.5, "mm"),
    gap = unit(0.5, "mm"),
    title_gap = unit(1, "mm"),
    graphics = lapply(pct_ticks, function(fraction) {
      force(fraction)
      function(x, y, w, h) {
        if (fraction > 0) {
          grid.circle(x, y, r = unit(radius_mm * sqrt(fraction), "mm"),
                      gp = gpar(fill = "black", col = NA))
        }
      }
    })
  )
)

pdf("./figure5/Figure5B_70.pdf", width = 6, height = 4, useDingbats = FALSE)
draw(figure5b, heatmap_legend_list = legends, heatmap_legend_side = "right")
dev.off()

saveRDS(
  list(
    avg_expr = avg_expr,
    pct_expr = pct_expr,
    row_order = row_order,
    subtypes = subtypes,
    subtype_cols = subtype_cols,
    expr_col = expr_col,
    radius_mm = radius_mm,
    bottom_labels = bottom_labels
  ),
  file = "./figure5/Figure5b_plot_data.rds"
)

# figures7c heatmap  -------------------------------------------------------

# Figure S7C upregulated markers by subtype
deg_s7c <- markers_5b %>%
  dplyr::filter(
    abs(avg_log2FC) > 0.58,
    p_val_adj  < 0.05
  ) %>%
  dplyr::mutate(cluster = factor(cluster, levels = subtypes)) %>%
  dplyr::arrange(cluster, dplyr::desc(avg_log2FC))

# Compute mean RNA expression across nine subtypes
avg_s7c <- AverageExpression(
  obj5b,
  assays = "RNA",
  features = unique(deg_s7c$gene),
  group.by = "subtype_use",
  layer = "data",
  verbose = FALSE
)$RNA

# Seurat may replace underscores with hyphens
colnames(avg_s7c) <- sub("^Mesenchymal-", "Mesenchymal_", colnames(avg_s7c))

# Preserve marker order and repeated genes across blocks
avg_s7c <- as.matrix(
  avg_s7c[as.character(deg_s7c$gene), subtypes, drop = FALSE]
)

# Apply log1p and standardize across subtypes
z_s7c <- t(scale(t(log1p(avg_s7c))))
z_s7c[!is.finite(z_s7c)] <- 0

labels_s7c <- paste0(
  c("SERPINE2", "CA10", "NCAM2", "SPP1", "NRG1",
    "GPM6A", "THSD4", "NDST4", "GPC3"),
  "+ Fib"
)

ht_s7c <- ComplexHeatmap::Heatmap(
  z_s7c,
  name = "s7c",
  col = circlize::colorRamp2(c(-3, 0, 3), c("#3288BD", "white", "#D73027")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  column_labels = labels_s7c,
  column_names_side = "top",
  column_names_rot = 45,
  column_names_gp = grid::gpar(fontsize = 6),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(
    subtype = colnames(z_s7c),
    col = list(subtype = subtype_cols),
    show_annotation_name = FALSE,
    show_legend = FALSE
  ),
  heatmap_legend_param = list(
    title = "Z-score",
    at = c(-3, 0, 3),
    title_gp = grid::gpar(fontsize = 6, fontface = "plain"),
    labels_gp = grid::gpar(fontsize = 6),
    grid_width = grid::unit(2, "mm"),
    legend_height = grid::unit(22, "mm")
  ),
  use_raster = FALSE
)

# Outline subtype marker blocks
blocks_s7c <- rle(as.character(deg_s7c$cluster))


pdf("./figures7/c.pdf", width = 2, height = 4)
ComplexHeatmap::draw(ht_s7c, heatmap_legend_side = "right")

ComplexHeatmap::decorate_heatmap_body("s7c", {
  grid::grid.rect(
    x = (match(blocks_s7c$values, subtypes) - 0.5) / ncol(z_s7c),
    y = 1 - (cumsum(blocks_s7c$lengths) - blocks_s7c$lengths / 2) / nrow(z_s7c),
    width = 1 / ncol(z_s7c),
    height = blocks_s7c$lengths / nrow(z_s7c),
    default.units = "npc",
    gp = grid::gpar(fill = NA, col = "black", lwd = 0.8)
  )
})

dev.off()

write.csv(deg_s7c, "./figures7/deg_s7c.csv", row.names = FALSE)



# Expression heatmap
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Load inputs
obj <- readRDS("alldata.rds")
DefaultAssay(obj) <- "RNA"
obj[["RNA"]] <- JoinLayers(obj[["RNA"]], layers = "data")

# Select genes
genes <- c(
  "SOX5", "RARB", "POU3F3", "LEF1", "GABPA",
  "ATF4", "DRAP1", "FOXC1", "ILF3", "MAZ",
  "SOX11", "ARID5B", "ATF3", "CEBPD", "EGR1",
  "JUN", "STAT3", "ETS1", "FLI1", "KLF7",
  "ZNF385D", "EBF1", "TCF7L2", "AHR", "ETV1",
  "MEF2A", "RFX3", "SMAD3", "TCF12", "TCF4",
  "ZBTB20", "RUNX2", "NFIX", "FOXP2", "ERG",
  "KLF3", "MAF", "NR3C1", "SOX9", "ZEB1",
  "BACH2", "FOSB", "FOXO3", "FOXP1", "KLF6",
  "MBNL2", "NFE2L2"
)

subtypes <- paste0("Mesenchymal_", 0:8)

subtype_cols <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  subtypes
)

# Compute mean expression
genes <- intersect(genes, rownames(obj))

avg <- AverageExpression(
  obj,
  assays = "RNA",
  features = genes,
  group.by = "subtype_use",
  layer = "data"
)$RNA
colnames(avg) <- gsub("-", "_", colnames(avg))
avg <- log1p(avg[genes, subtypes, drop = FALSE])

# Standardize each gene
mat <- t(scale(t(avg)))
mat[is.na(mat)] <- 0
mat <- pmax(pmin(mat, 2), -2)

# Draw the heatmap

col_fun <- colorRamp2(
  seq(-2, 2, length.out = 7),
  c("#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF",
    "#FEE090", "#FC8D59", "#D73027")
)

ht <- Heatmap(
  mat,
  name = "Expression",
  col = col_fun,
  width = unit(ncol(mat) * 4, "mm"),
  height = unit(nrow(mat) * 2, "mm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 6),
  top_annotation = HeatmapAnnotation(
    subtype = colnames(mat),
    col = list(subtype = subtype_cols),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    simple_anno_size = unit(1, "mm")
  ),
  rect_gp = gpar(col = "white", lwd = 0.3),
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 6),
    labels_gp = gpar(fontsize = 5),
    legend_height = unit(15, "mm"),
    grid_width = unit(2, "mm"),
    at = c(-2,-1,0,1, 2)
  )
)

# Save plots
pdf("./scenic/figure5h/TF_expression_heatmap_LEGEND.pdf", width = 4, height = 4)
#draw(ht, show_heatmap_legend = FALSE, show_annotation_legend = FALSE)
draw(ht, heatmap_legend_side = "right")
dev.off()


# deg number --------------------------------------------------------------
# Count all eligible DEGs for each subtype
deg_count_5f <- deg_s7c %>%
  dplyr::count(cluster, name = "n_deg", .drop = FALSE) %>%
  dplyr::mutate(y = length(subtypes) + 1 - match(cluster, subtypes))

# Use up to 200 genes per subtype for GO enrichment
top200_5f <- deg_s7c %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_head(n = 200) %>%
  dplyr::ungroup()

go_5f <- clusterProfiler::compareCluster(
  gene ~ cluster,
  data = top200_5f,
  fun = "enrichGO",
  OrgDb = org.Hs.eg.db::org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)
go_5f <- go_5f@compareClusterResult
go_5f <- go_5f[which(go_5f$p.adjust<0.05),]
write.csv(deg_count_5f, "./figure5/degnumber_5f.csv", row.names = FALSE)
write.csv(go_5f, "./figure5/go_5f.csv", row.names = FALSE)




# FeaturePlot_scCustom ----------------------------------------------------


DefaultAssay(obj5b) <- "RNA"

FeaturePlot_scCustom(
  seurat_object = obj5b,
  features = "GPC3",
  reduction = "umap.integrated.rpca",
  pt.size = 0.1
)

