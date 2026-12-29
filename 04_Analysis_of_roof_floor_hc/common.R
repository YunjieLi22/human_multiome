dir.create("results", showWarnings = FALSE)
types <- c("RMC1", "RMC2", "RPC", "Mitotic RPC", "MPC", "MC", "FPC",
           "Mitotic FPC", "ISC/IDC", "KOC", "MSDC", "SDC", "HC", "OSC/HeC", "RC")
stages <- c("pcw10_11", "pcw14", "pcw16_17")
stage <- function(x) {
  x <- as.character(x)
  x[x %in% c("pcw10", "pcw11")] <- stages[1]
  x[x %in% c("pcw16", "pcw17")] <- stages[3]
  if (!all(x %in% stages)) stop("Check the stage labels")
  x
}

# One barcode file per assignment in the source scripts.
gate <- function(key) {
  path <- file.path("data/gates", paste0(key, ".txt"))
  if (!file.exists(path)) {
    if (Sys.getenv("REH_STRICT") == "1") stop("Missing ", path)
    warning("Provisional labels. Skipping ", path, call. = FALSE)
    return(character())
  }
  trimws(readLines(path, warn = FALSE))
}

save_gate <- function(object, reduction, key) {
  stopifnot(interactive())
  xy <- SeuratObject::Embeddings(object, reduction)
  plot(xy, pch = 16, col = "grey", cex = 0.3)
  ids <- gatepoints::fhs(xy, pch = 16, col = "red3", cex = 0.3, mark = TRUE)
  dir.create("data/gates", recursive = TRUE, showWarnings = FALSE)
  writeLines(as.character(ids), file.path("data/gates", paste0(key, ".txt")))
}
