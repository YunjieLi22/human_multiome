# Original age-specific cluster identities and manual cell selections.
type_map <- read.delim("config/maintypes.tsv", colClasses = "character")
resolutions <- c(pcw11 = 0.15, pcw14 = 0.20, pcw16 = 0.15, pcw17 = 0.15)

cluster_age <- function(obj, age) {
  if (!age %in% names(resolutions)) stop("Unsupported age: ", age)
  obj <- FindClusters(obj, graph.name = "wsnn", resolution = resolutions[[age]])
  if (age %in% c("pcw14", "pcw16")) {
    obj <- NormalizeData(obj, assay = "RNA")
    obj <- FindVariableFeatures(obj, assay = "RNA")
    obj$batch <- age
  }
  obj
}

# Use a separate named vector of reviewed cell IDs for each manual annotation.
check_ids <- function(ids, obj) {
  if (anyDuplicated(ids) || !all(ids %in% colnames(obj))) {
    stop("Check for duplicate or unknown cell IDs in the selection.")
  }
}

label_age <- function(obj, age, mitotic_ids = NULL, overrides = NULL) {
  map <- type_map[type_map$age == age, ]
  if (!nrow(map) || !all(obj$age == age)) stop("Check the age and cluster map.")
  ids <- as.character(obj$seurat_clusters)
  if (age == "pcw16") {
    if (is.null(mitotic_ids)) stop("Supply the PCW16 cells selected for cluster 20.")
    check_ids(mitotic_ids, obj)
    ids[colnames(obj) %in% mitotic_ids] <- "20"
    obj$new_clusters <- ids
    Idents(obj) <- ids
  }
  labels <- map$maintype[match(ids, map$cluster)]
  if (!is.null(overrides)) {
    if (is.null(names(overrides))) stop("Name each override by cell ID.")
    check_ids(names(overrides), obj)
    labels[match(names(overrides), colnames(obj))] <- unname(as.character(overrides))
  }
  if (anyNA(labels) || !all(labels %in% type_map$maintype)) {
    stop("Unmapped clusters or unrecognized main types. Review the cluster assignments.")
  }
  obj$maintype <- labels
  obj
}

# Optional interactive gate from the source. Save the IDs for a repeatable run.
select_cells <- function(obj) {
  xy <- Embeddings(obj, "wnn.umap")
  plot(xy, pch = 16, col = "grey", cex = 0.5)
  gatepoints::fhs(xy, pch = 16, col = "red3", cex = 0.5, mark = TRUE)
}
