source("common.R")
source("preprocessing/export.R")
phase <- match.arg(commandArgs(TRUE)[1], c("lineage", "stage", "all"))
runs <- readLines(file.path(root, paste0(phase, ".txt")))
parent <- readRDS(file.path(out, paste0(phase, "_input.rds")))
assigned <- setNames(rep(NA_character_, ncol(parent)), colnames(parent))
field <- if (phase == "all") "newtype_final" else "newtype"

for (run in runs) {
  x <- readRDS(file.path(root, run, "clustered.rds"))
  path <- file.path("results/review", paste0(run, ".csv"))
  if (phase == "stage" && !file.exists(path)) {
    path <- file.path("results/review", paste0(run, "_template.csv"))
  }
  if (!file.exists(path)) stop("Missing marker-reviewed labels in ", path)
  d <- align_table(path, colnames(x))
  stopifnot(field %in% names(d), identical(d$cluster, as.character(Idents(x))))
  labels <- trimws(d[[field]])
  if (anyNA(labels) || any(!nzchar(labels)) || any(labels == "unknown")) {
    stop("Incomplete ", field, " in ", path)
  }
  if (phase == "all" && !all(labels %in% types)) stop("Unexpected final labels in ", path)
  assigned[colnames(x)] <- labels
  x[[field]] <- labels
  Idents(x) <- field
  saveRDS(x, file.path(out, paste0(run, ".rds")))
}
stopifnot(!anyNA(assigned))
if (phase != "all") {
  # Recombine paired counts by original barcode, retaining a common feature space.
  parent$newtype <- unname(assigned[colnames(parent)])
  export_round(parent, if (phase == "lineage") "stage" else "all")
} else {
  write.csv(x[[]][, c("age", "stage", "batch", "lineage", "newtype", "newtype_final")],
            "results/final_annotations.csv")
}
