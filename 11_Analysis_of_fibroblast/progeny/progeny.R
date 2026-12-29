# Source after integration, or provide a normalized Seurat object as an RDS.
library(Seurat)

work <- Sys.getenv("MESENCHYMAL_WORKDIR", unset = getwd())
out <- file.path(work, "progeny")
if (!exists("m_merge")) m_merge <- readRDS(file.path(work, "data", "m_merge.rds"))

subtypes <- paste0("Mesenchymal_", 0:8)
ages <- c("pcw10_11", "pcw14", "pcw16_17")
meta <- m_merge[[]][, c("subtype_use", "new_age"), drop = FALSE]
if (any(!meta$subtype_use %in% subtypes) || any(!meta$new_age %in% ages)) {
  stop("Check subtype_use and new_age against the expected labels in README.md.")
}

# Join split RNA layers before scoring normalized expression.
if (inherits(m_merge[["RNA"]], "Assay5")) {
  m_merge <- JoinLayers(m_merge, assay = "RNA")
}
rna <- GetAssayData(m_merge, assay = "RNA", layer = "data")
stopifnot(nrow(rna) > 0, setequal(colnames(rna), rownames(meta)))
raw_scores <- progeny::progeny(as.matrix(rna), organism = "Human",
                               top = 500, perm = 1, scale = FALSE)
m_merge[["progeny"]] <- CreateAssayObject(data = t(raw_scores))
m_merge <- ScaleData(m_merge, assay = "progeny")
scores <- t(as.matrix(GetAssayData(m_merge, assay = "progeny", layer = "scale.data")))
stopifnot(setequal(rownames(scores), rownames(meta)), all(is.finite(scores)))
meta <- meta[rownames(scores), , drop = FALSE]

# Pool cells directly for the heatmap, then summarize separately for Figure 5G.
pooled <- aggregate(scores, list(subtype_use = meta$subtype_use), mean)
by_age <- aggregate(scores, meta, mean)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(pooled, file.path(out, "activity_by_subtype.csv"), row.names = FALSE)
write.csv(by_age, file.path(out, "activity_by_age_subtype.csv"), row.names = FALSE)

# Optional exploratory plots from the original workflow.
if (isTRUE(getOption("progeny.diagnostics"))) {
  model <- progeny::model_human_full
  model <- dplyr::slice_min(dplyr::group_by(model, pathway), p.value, n = 200)
  density_plot <- ggplot2::ggplot(model, ggplot2::aes(weight, fill = pathway)) +
    ggplot2::geom_density() + ggplot2::facet_wrap(~ pathway, scales = "free") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")
  ggplot2::ggsave(file.path(out, "weights.pdf"), density_plot, width = 10, height = 7)
  mat <- t(as.matrix(pooled[, -1, drop = FALSE]))
  colnames(mat) <- pooled$subtype_use
  palette_fun <- circlize::colorRamp2(seq(-1, 1, 0.5),
    c("#2980d3", "#a0d3f4", "#fdfefe", "#fea888", "#d72c23"))
  pdf(file.path(out, "activity_heatmap.pdf"), width = 9)
  tryCatch(ComplexHeatmap::draw(ComplexHeatmap::Heatmap(
    mat, name = "Activity", col = palette_fun, cluster_columns = FALSE
  )), finally = dev.off())
}
