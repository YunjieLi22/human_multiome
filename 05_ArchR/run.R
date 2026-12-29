# Run from the project root. Each stage can be invoked separately.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript run.R maintype|reh STAGE [input_directory]")
dataset <- match.arg(args[1], c("maintype", "reh"))
stage <- args[2]
input <- if (length(args) >= 3) args[3] else "data"
out <- file.path("results", dataset)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
project <- file.path(out, "project")
source(file.path(dataset, "settings.R"))
steps <- c("fragments", "project", "peaks", "p2g", "bulk", "select", "intersect",
           "expression", "motifs", "enrich")
panels <- if (dataset == "maintype") c("S1F", "1F", "1G", "1H") else c("S4A", "3A", "3B")
todo <- switch(stage, all = c(steps, panels), analysis = steps, figures = panels, stage)
optional <- c("jaspar", if (dataset == "maintype") "1F_original")
if (!all(todo %in% c(steps, panels, optional))) stop("Unknown stage for ", dataset)
needs_project <- c("project", "peaks", "p2g", "bulk", "intersect", "expression",
                   "motifs", "enrich", "jaspar", "1F", "1F_original")
if (any(todo %in% c("fragments", needs_project))) {
  library(Seurat)
  library(Signac)
  library(ArchR)
  library(GenomicRanges)
  library(SummarizedExperiment)
  library(BSgenome.Hsapiens.UCSC.hg38)
  set.seed(1)
  addArchRThreads(threads = 16)
  addArchRGenome("hg38")
}
for (file in sort(Sys.glob("0[1-5].*/*.R"))) source(file)
if (any(todo %in% panels)) {
  source("06.Figures/heatmaps.R")
  for (file in list.files(file.path(dataset, "figures"), pattern = "[.]R$", full.names = TRUE))
    source(file)
}
proj <- NULL
for (step in todo) {
  message(dataset, " / ", step)
  if (step %in% setdiff(needs_project, "project") && is.null(proj))
    proj <- loadArchRProject(path = project)
  switch(step,
    fragments = run_fragments(),
    project = { proj <- build_project() },
    peaks = { proj <- call_peaks(proj) },
    p2g = { proj <- add_links(proj) },
    bulk = run_bulk(proj),
    select = select_ccres(),
    intersect = intersect_links(proj),
    expression = linked_expression(proj),
    motifs = { proj <- annotate_motifs(proj) },
    jaspar = { proj <- add_jaspar(proj) },
    enrich = enrich_linked(proj),
    "1F" = plot_1F(proj),
    "1F_original" = plot_1F(proj, filtered = FALSE),
    get(paste0("plot_", step))()
  )
  if (step %in% c("project", "peaks", "p2g", "motifs", "jaspar"))
    proj <- saveArchRProject(ArchRProj = proj, outputDirectory = project, load = TRUE)
}
