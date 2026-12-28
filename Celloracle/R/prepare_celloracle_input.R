# CellOracle | Prepare matched expression and cell metadata for both perturbation analyses.
# Stratified subsampling and Seurat-to-CellOracle input export.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Provide the project directory")
setwd(args[1])
dir.create("celloracle", showWarnings = FALSE, recursive = TRUE)
library(Seurat)
library(SeuratObject)
adata <- readRDS("./data/reh_combine_new.rds")
table(adata$subtype_merge,adata$age)
DimPlot(adata,reduction = "wnn.umap",group.by = "subtype_merge")
DimPlot(adata,reduction = "wnn.umap",group.by = "age")
Idents(adata) <- adata$batch



set.seed(123)
meta <- adata[[]]
cells <- unlist(lapply(split(rownames(meta), meta$subtype_merge), function(x) {
  if (length(x) <= 3000) return(x)
  
  groups <- split(x, as.character(meta[x, "age"]))
  quota <- 3000 * lengths(groups) / length(x)
  n <- floor(quota)
  
  
  i <- head(order(quota - n, decreasing = TRUE), 3000 - sum(n))
  n[i] <- n[i] + 1L
  
  unlist(Map(function(g, k) sample(g, k), groups, n), use.names = FALSE)
}), use.names = FALSE)

adata_sub <- subset(adata, cells = colnames(adata)[colnames(adata) %in% cells])

table(adata_sub$subtype_merge, adata_sub$age)
saveRDS(adata_sub, "./data/reh_combine_new_sub3000.rds")





data <- adata_sub
data[["RNA3"]] <- as(object = data[["RNA"]], Class = "Assay")
DefaultAssay(data) <- 'RNA3'
library(SeuratDisk)
data@assays[["RNA3"]]@scale.data <- as.matrix(data@assays[["RNA3"]]@data)
data@assays[["RNA3"]]@data <- data@assays[["RNA3"]]@counts
data$UMAP1 <- data@reductions[["wnn.umap"]]@cell.embeddings[,1]
data$UMAP2 <- data@reductions[["wnn.umap"]]@cell.embeddings[,2]

SaveH5Seurat(data, filename = "./celloracle/multiome.h5Seurat")
Convert("./celloracle/multiome.h5Seurat", dest = "h5ad",assay = "RNA3")

metadata <- data@meta.data
write.csv(metadata, "./celloracle/metadata.csv", row.names = TRUE)


DimPlot(adata_sub,reduction = "wnn.umap",group.by = "subtype_merge",label = T)+NoLegend()

DimPlot(adata_sub,reduction = "wnn.umap",group.by = "age",label = T)+NoLegend()

