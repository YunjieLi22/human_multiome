source("common.R")
source("clustering/source_rules.R")
phase <- match.arg(commandArgs(TRUE)[1], c("lineage", "stage", "all"))
settings <- read.csv("clustering/settings.csv", row.names = 1)
parent <- readRDS(file.path(out, paste0(phase, "_input.rds")))

coordinates <- function(path, ids, key) {
  d <- align_table(path, ids)
  a <- as.matrix(d[, names(d) != "barcode", drop = FALSE])
  storage.mode(a) <- "double"
  stopifnot(all(is.finite(a)))
  dimnames(a) <- list(ids, paste0(key, seq_len(ncol(a))))
  CreateDimReducObject(embeddings = a, key = key, assay = "RNA")
}

cluster_run <- function(run) {
  folder <- file.path(root, run)
  cfg <- settings[run, ]
  ids <- readLines(file.path(folder, "barcodes.tsv"))
  x <- subset(parent, cells = ids)
  ids <- colnames(x)
  x[["multivi"]] <- coordinates(file.path(folder, "latent.csv"), ids, "MULTIVI_")
  n <- ncol(Embeddings(x, "multivi"))
  dims <- if (cfg$dims == "all") seq_len(n) else seq_len(as.integer(cfg$dims))
  if (max(dims) > n || ncol(x) <= cfg$k) stop("Check dimensions and k for ", run)
  x <- FindNeighbors(x, reduction = "multivi", dims = dims, k.param = cfg$k,
                     graph.name = c("multivi_nn", "multivi_snn"))
  x <- FindClusters(x, graph.name = "multivi_snn", resolution = cfg$resolution,
                    algorithm = cfg$algorithm, cluster.name = "multivi_cluster")
  if (phase == "all") {
    x[["umap"]] <- coordinates(file.path(folder, "umap.csv"), ids, "UMAP_")
  } else {
    x <- RunUMAP(x, reduction = "multivi", dims = dims, reduction.name = "umap",
                 n.neighbors = min(30L, length(ids) - 1L), min.dist = 0.3)
  }
  review <- data.frame(barcode = ids, stage = x$stage, lineage = x$lineage,
                       subtype_merge = x$subtype_merge, cluster = as.character(Idents(x)))
  if (phase == "lineage") {
    review$historical_hint <- suggest_lineage(run, review$cluster, x$subtype_merge)
    review$newtype <- ""
  } else {
    review$newtype <- as.character(x$newtype)
    if (run == "dchc_16") review$newtype <- late_labels(review$newtype, x$subtype_merge)
    if (phase == "all") {
      if (all(c("clusters2", "subcluster") %in% names(x[[]]))) {
        review$historical_hint <- historical_labels(x$clusters2, x$subcluster)
      }
      review$newtype_final <- ""
    }
  }
  write.csv(review, file.path("results/review", paste0(run, "_template.csv")), row.names = FALSE)
  if (length(unique(Idents(x))) > 1) {
    markers <- FindAllMarkers(x, assay = "RNA", only.pos = TRUE, min.pct = 0.25,
                              logfc.threshold = 0.25)
    write.csv(markers, file.path("results/markers", paste0(run, ".csv")), row.names = FALSE)
  }
  saveRDS(x, file.path(folder, "clustered.rds"))
}

for (run in readLines(file.path(root, paste0(phase, ".txt")))) cluster_run(run)
