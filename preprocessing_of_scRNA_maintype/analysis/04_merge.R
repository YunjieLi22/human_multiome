# Merge the three mapped groups and correct the pooled PCA embedding by batch.
merge_ages <- function(mapped) {
  ages <- c("pcw11", "pcw14", "pcw16")
  stopifnot(all(ages %in% names(mapped)))
  objects <- lapply(ages, function(age) {
    obj <- mapped[[age]]
    obj$batch <- obj$orig.ident
    obj$age <- age
    obj$tag <- "scRNA"
    DefaultAssay(obj) <- "RNA"
    obj <- JoinLayers(obj, assay = "RNA")
    normalize_rna(obj)
  })
  scRNA <- integrate_clusters(objects)
  scRNA <- harmony::RunHarmony(scRNA, group.by.vars = "batch", reduction.use = "pca")
  scRNA <- RunUMAP(scRNA, dims = 1:20, reduction = "harmony",
                   reduction.name = "harmony.umap")
  scRNA$new_age <- scRNA$age
  scRNA$new_age[scRNA$new_age == "pcw11"] <- "pcw10_11"
  scRNA$new_age[scRNA$new_age == "pcw16"] <- "pcw16_17"
  scRNA
}
