library(Seurat)

atlas <- readRDS("data/seurat.macaque.maintype.rds.gz")
ages <- list(
  "1 year" = "macaque_1Y",
  "5 years" = c("macaque_5Y_2", "macaque_5Y_1_1", "macaque_5Y_1_2"),
  "11 years" = "macaque_11Y"
)
genes <- c("LPAR3", "VIPR2")
stopifnot("umap" %in% Reductions(atlas),
          "classification_big_final" %in% colnames(atlas[[]]),
          all(unlist(ages) %in% atlas$age), all(genes %in% rownames(atlas)))
Idents(atlas) <- "age"
dir.create("results", showWarnings = FALSE)
saveRDS(list(atlas = atlas, ages = ages, genes = genes), "results/macaque.rds")
