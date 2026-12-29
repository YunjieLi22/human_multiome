# Hearing-associated variants | Define GRCh38 resources and shared table utilities for the overlap workflow.

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
})
root <- Sys.getenv("GWAS_ANALYSIS_WORK")
if (!nzchar(root)) stop("Set GWAS_ANALYSIS_WORK to the writable analysis workspace")
data_dir <- file.path(dirname(root), "data")
scenic_dir <- file.path(data_dir, "reh_scenicplus_output")
chain_file <- Sys.getenv("GWAS_CHAIN_FILE")
dirs <- c("01_data_qc", "02_variant_annotation", "03_overlap", "04_integrated",
          "05_summary", "06_figures", "07_report", "logs", "tmp")
for (path in dirs) dir.create(file.path(root, path), showWarnings = FALSE)
p <- function(...) file.path(root, ...)
chromosomes <- paste0("chr", c(seq_len(22), "X", "Y", "M"))
genome38 <- BSgenome.Hsapiens.UCSC.hg38
chr_length <- seqlengths(genome38)[chromosomes]
setDTthreads(1L)
workers <- 6L  # Leave CPU capacity for the coordinating process and I/O.
read_tsv <- function(path, ...) fread(path, sep = "\t", quote = "", na.strings = c("", ".", "NA"), ...)
read_xlsx <- function(path, sheet) as.data.table(readxl::read_excel(path, sheet = sheet, .name_repair = "minimal"))
write_table <- function(dt, path) {
  tmp <- tempfile(".table-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  fwrite(dt, tmp, sep = "\t", quote = FALSE, na = "",
         compress = if (endsWith(path, ".gz")) "gzip" else "none", nThread = 1L)
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}
save_stage <- function(object, path) {
  tmp <- tempfile(".stage-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object, tmp, compress = FALSE)
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}
require_fields <- function(dt, fields, label) {
  if (!all(fields %in% names(dt))) stop(label, ": missing ", paste(setdiff(fields, names(dt)), collapse = ", "))
}
chrom <- function(x) {
  y <- sub("^chr", "", trimws(x), ignore.case = TRUE)
  y[y %chin% "MT"] <- "M"
  paste0("chr", y)
}
unique_text <- function(x) {
  x <- sort(unique(as.character(x[!is.na(x) & x != "" & x != "."])))
  if (length(x)) paste(x, collapse = " | ") else NA_character_
}
min_num <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
max_num <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
message_stage <- function(x) message(format(Sys.time(), "%F %T"), " ", x)
check_workers <- function(result) {
  bad <- vapply(result, inherits, logical(1), "try-error") | vapply(result, is.null, logical(1))
  if (any(bad)) stop("Worker failures: ", paste(names(result)[bad], unlist(result[bad]), collapse = " / "))
}
gr <- function(chr, start, end, strand = "*") {
  GRanges(chr, IRanges(start, end), strand = strand)
}
paste_key <- function(chr, pos, ref, alt) paste(chr, pos, ref, alt, sep = ":")
