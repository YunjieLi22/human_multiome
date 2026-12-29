conditions <- c("Control", "IRX2", "ATOH1/POU4F3", "ATOH1/POU4F3/IRX2")
cell_types <- c(paste("Org cell", 1:6), "Org HC")

read_conditions <- function(root, manifest = "AP_IRX2_OE/config/samples.tsv") {
  info <- read.delim(manifest, stringsAsFactors = FALSE)
  stopifnot(setequal(info$condition, conditions), !anyDuplicated(info$sample),
            !anyDuplicated(info$folder))
  objects <- lapply(seq_len(nrow(info)), function(i) {
    row <- info[i, ]
    counts <- Read10X(file.path(root, row$folder, "filtered_feature_bc_matrix"))
    obj <- CreateSeuratObject(counts, project = row$sample, min.cells = 3, min.features = 200)
    obj$condition <- row$condition
    obj$sample_id <- row$sample
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
    m <- obj[[]]
    keep <- m$nFeature_RNA > 200 & m$nFeature_RNA < row$max_features &
      m$nCount_RNA > 200 & m$nCount_RNA < 40000 & m$percent.mt < 10
    obj <- subset(obj, cells = rownames(m)[which(keep)])
    RenameCells(obj, add.cell.id = row$sample)
  })
  setNames(objects, info$sample)
}
