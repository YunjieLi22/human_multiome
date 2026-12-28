build_project <- function() {
  report <- read.delim(file.path(out, "fragments.tsv"))
  dir.create(file.path(out, "arrows"), showWarnings = FALSE)
  arrows <- createArrowFiles(
    inputFiles = report$path, sampleNames = report$library,
    outputNames = file.path(out, "arrows", report$library),
    minTSS = 4, minFrags = 500, addTileMat = TRUE, addGeneScoreMat = TRUE
  )
  proj <- ArchRProject(ArrowFiles = arrows, outputDirectory = project, copyArrows = TRUE)
  if (dataset == "maintype" && "DoubletEnrichment" %in% colnames(getCellColData(proj)))
    proj <- filterDoublets(proj)
  proj <- addIterativeLSI(proj, useMatrix = "TileMatrix", name = "IterativeLSI")
  proj <- addClusters(input = proj, reducedDims = "IterativeLSI")
  proj <- addUMAP(proj, reducedDims = "IterativeLSI")
  proj <- addImputeWeights(proj)

  ids <- getCellNames(proj)
  meta <- readRDS(file.path(input, object_file))[[]]
  donors <- if (dataset == "maintype") {
    read.csv(file.path(input, "multiome_metadata.csv"), row.names = 1)
  } else meta
  types <- as.character(meta[ids, label])
  if (!all(types %in% groups)) stop("Check cell IDs and labels in ", label)
  columns <- list(individual = donors[ids, "sample"], age = donors[ids, "new_age"])
  columns[[field]] <- types
  columns[[paste0(field, "_ordered")]] <- factor(types, levels = groups)
  for (key in names(columns)) {
    v <- columns[[key]]
    if (length(v) != length(ids) || anyNA(v)) stop("Missing metadata for ", key)
    proj <- addCellColData(proj, data = v, cells = ids, name = key, force = TRUE)
  }
  proj
}

# Optional source branch. The excluded cell IDs were not supplied.
exclude_cells <- function(proj, cells1, destination) {
  stopifnot(length(cells1) > 0, all(cells1 %in% getCellNames(proj)))
  subsetArchRProject(proj, cells = setdiff(getCellNames(proj), cells1),
                     outputDirectory = destination, dropCells = TRUE)
}
