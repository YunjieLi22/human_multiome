# Read the control and NFIB overexpression libraries separately.
read_organoid <- function(cellranger, folder, batch, max_features) {
  counts <- Read10X(file.path(cellranger, folder, "filtered_feature_bc_matrix"))
  obj <- CreateSeuratObject(counts = counts, project = batch, min.cells = 3, min.features = 200)
  obj$batch <- batch
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < max_features &
           nCount_RNA > 200 & nCount_RNA < 40000 & percent.mt < 10)
}

read_conditions <- function(cellranger) {
  list(con = read_organoid(cellranger, "Con2", "con", 7500),
       NFIB = read_organoid(cellranger, "NFIB", "NFIB", 6000))
}

# Optional per-library analysis from the original non-integrated branch.
preprocess_seurat <- function(obj) {
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  obj <- ScaleData(obj, features = VariableFeatures(obj), vars.to.regress = "percent.mt")
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30)
  obj <- FindNeighbors(obj, dims = 1:30)
  obj <- FindClusters(obj, resolution = 0.5)
  RunUMAP(obj, dims = 1:30)
}
