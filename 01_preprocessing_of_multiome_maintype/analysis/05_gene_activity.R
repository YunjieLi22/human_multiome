# Rebuild fragments for objects whose stored barcodes no longer match their cell IDs.
# The same procedure covers all libraries, including PCW11 and PCW17.
rebuild_fragments <- function(obj, data_dir, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ids <- as.character(obj$orig.ident)
  if (!all(ids %in% libraries$library_id)) stop("Check library IDs in orig.ident.")
  samples <- unique(ids)
  fragments <- lapply(samples, function(id) {
    cells <- colnames(obj)[ids == id]
    path <- file.path(data_dir, libraries$fragments[match(id, libraries$library_id)])
    tab <- data.table::fread(path, header = FALSE, skip = "auto")
    if (ncol(tab) < 4) stop("Invalid fragment file: ", path)
    tab$V4 <- paste0(id, "#", tab$V4)
    tab <- tab[tab$V4 %in% cells, ]
    matched <- unique(tab$V4)
    message(id, ": ", length(matched), " of ", length(cells), " cells matched")
    if (!setequal(matched, cells)) stop("Incomplete fragment matches for ", id)
    file <- file.path(out, paste0(id, "_renamed.tsv"))
    data.table::fwrite(tab, file, sep = "\t", col.names = FALSE)
    gz <- Rsamtools::bgzip(file, dest = paste0(file, ".gz"), overwrite = TRUE)
    Rsamtools::indexTabix(gz, format = "bed")
    file.remove(file)
    Signac::CreateFragmentObject(path = gz, cells = matched, validate.fragments = TRUE)
  })
  Fragments(obj[["ATAC"]]) <- NULL
  Fragments(obj[["ATAC"]]) <- fragments
  obj
}

add_gene_activity <- function(obj) {
  DefaultAssay(obj) <- "ATAC"
  activity <- GeneActivity(obj)
  obj[["gene_activity"]] <- CreateAssay5Object(counts = activity)
  NormalizeData(obj, assay = "gene_activity")
}

find_markers <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  Idents(obj) <- "maintype_final"
  markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
  if (!nrow(markers)) stop("No RNA markers returned.")
  top20 <- dplyr::slice_head(dplyr::group_by(markers, cluster), n = 20)
  list(all = markers, top20 = dplyr::ungroup(top20))
}
