samples <- read.delim("config/samples.tsv", stringsAsFactors = FALSE)

# Apply the strict inequalities from each sample's original QC filter.
passes_qc <- function(meta, rule) {
  mt <- if (rule$age == "pcw11") meta$percent.mt else meta$MT
  meta$nFeature_RNA > rule$min_features & meta$nFeature_RNA < rule$max_features &
    meta$nCount_RNA > rule$min_counts & meta$nCount_RNA < rule$max_counts &
    mt < rule$max_mt
}

normalize_rna <- function(obj) {
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
}

prepare_age <- function(age, data_dir) {
  rows <- samples[samples$age == age, ]
  if (!nrow(rows)) stop("Unknown age: ", age)
  lapply(seq_len(nrow(rows)), function(i) {
    rule <- rows[i, ]
    counts <- Read10X_h5(file.path(data_dir, rule$file))
    obj <- CreateSeuratObject(counts = counts, project = rule$sample)
    mt_field <- if (age == "pcw11") "percent.mt" else "MT"
    obj[[mt_field]] <- PercentageFeatureSet(obj, pattern = "^MT-")
    keep <- which(passes_qc(obj[[]], rule))
    if (!length(keep)) stop("No cells passed QC for ", rule$sample)
    normalize_rna(subset(obj, cells = colnames(obj)[keep]))
  })
}
