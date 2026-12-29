# Keep raw barcodes in the fragment files. ArchR adds the library prefix.
prepare_fragments <- function(ids, files, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lib <- sub("#.*", "", ids)
  if (anyDuplicated(ids) || !all(grepl("#", ids)) || !all(lib %in% names(files)))
    stop("Expected unique library#barcode cell IDs from fragments.tsv.")
  result <- list()
  for (id in names(files)[names(files) %in% lib]) {
    target <- sub("^[^#]+#", "", ids[lib == id])
    tab <- data.table::fread(files[[id]], header = FALSE, select = 1:5)
    tab <- tab[tab$V4 %in% target, ]
    found <- unique(tab$V4)
    if (!length(found)) stop("No matching fragments for ", id)
    if (length(found) < length(target)) warning("Partial barcode match for ", id)
    data.table::setorder(tab, V1, V2, V3)
    path <- file.path(out, paste0(id, "_fragments.tsv"))
    data.table::fwrite(tab, path, sep = "\t", col.names = FALSE)
    gz <- Rsamtools::bgzip(path, dest = paste0(path, ".gz"), overwrite = TRUE)
    Rsamtools::indexTabix(gz, format = "bed")
    file.remove(path)
    result[[id]] <- data.frame(library = id, target = length(target), matched = length(found),
                               path = normalizePath(gz))
  }
  do.call(rbind, result)
}

run_fragments <- function() {
  manifest <- read.delim("01.ArchR_project/fragments.tsv")
  paths <- file.path(input, manifest$filename)
  if (dataset == "reh" && file.exists("results/maintype/fragments.tsv")) {
    prior <- read.delim("results/maintype/fragments.tsv")
    paths <- prior$path[match(manifest$library, prior$library)]
  }
  ids <- colnames(readRDS(file.path(input, object_file)))
  report <- prepare_fragments(ids, setNames(paths, manifest$library), file.path(out, "fragments"))
  write.table(report, file.path(out, "fragments.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}
