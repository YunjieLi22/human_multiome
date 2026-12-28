# Mesenchymal analysis | Prepare genomic intervals and expression inputs for the S7 plots.
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)

root <- Sys.getenv("MESENCHYMAL_WORKDIR")
frag_dir <- Sys.getenv("MESENCHYMAL_FRAGMENTS")
out_dir <- file.path(root, "figures7gh", "new")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ages_keep <- c("pcw11", "pcw14", "pcw16")
pairs <- data.frame(tf = c("CREB5","KLF6","ETV1"), target = c("TNC","GPC3","GPM6A"))
tfs <- pairs$tf
scdir <- file.path(root, "scenic/combined/scenicplus_outs")
reg <- read.delim(file.path(scdir, "eRegulon_direct.tsv"))
ann <- read.delim(file.path(scdir, "genome_annotation.tsv"))
settings <- lapply(seq_len(nrow(pairs)), function(j) {
tf <- pairs$tf[j]
target <- pairs$target[j]
prefix <- file.path(out_dir, paste0("S7_auto_", tf, "_", target))
hits <- reg[reg$TF == tf & reg$Gene == target & is.finite(reg$triplet_rank), ]
if (!nrow(hits)) stop("No matching direct CRE for ", tf, " -> ", target)
hits <- hits[order(hits$triplet_rank, hits$Region), ]
write.csv(hits, paste0(prefix, "_candidates.csv"), row.names = FALSE)

# Convert the BED start to one-based coordinates
loc <- strsplit(hits$Region[1], "[:-]")[[1]]
chr <- loc[1]
cre <- c(as.numeric(loc[2]) + 1, as.numeric(loc[3]))
cre_gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(cre[1], cre[2]))
tss <- ann$Transcription_Start_Site[ann$Gene == target & ann$Chromosome == chr]
tss <- tss[is.finite(tss)]
if (!length(tss)) stop("No target TSS on the same chromosome")
tss <- tss[which.min(abs(tss - mean(cre)))]
region <- sprintf("%s-%d-%d", chr, max(1, min(tss, cre) - 10000), max(tss, cre) + 10000)
message("CRE: ", hits$Region[1], "  Window ", region)


list(tf=tf, target=target, prefix=prefix, chr=chr, cre=cre, tss=tss, region=region, rank=hits$triplet_rank[1])
})
cre_gr <- GenomicRanges::GRanges(
  vapply(settings, function(x) x$chr, character(1)),
  IRanges::IRanges(vapply(settings, function(x) x$cre[1], numeric(1)),
                   vapply(settings, function(x) x$cre[2], numeric(1))))
# Extract plotting matrices and metadata at each age
reuse <- identical(Sys.getenv("S7_REUSE"), "yes")
if (reuse) cache <- readRDS("S7_raw_subset.rds")
parts <- if (reuse) cache$parts else lapply(c(11L, 14L, 16L), function(w) {
  message("Reading mesenchymal_", w, ".rds")
  sn <- readRDS(file.path(root, "data", sprintf("mesenchymal_%d.rds", w)))

  meta <- sn[[]]
  meta <- meta[tolower(as.character(meta$age)) %in% ages_keep,
               c("age", "sample", "subtype", "nCount_ATAC"), drop = FALSE]
  cells <- rownames(meta)

  rna <- sn[["RNA"]]
  atac <- sn[["ATAC"]]
  if (!all(tfs %in% rownames(rna))) stop("RNA missing ", paste(setdiff(tfs, rownames(rna)), collapse=", "), ", PCW", w)
  list(
    meta = meta,
    rna_counts = LayerData(rna, layer = "counts")[tfs, cells, drop = FALSE],
    rna_data = LayerData(rna, layer = "data")[tfs, cells, drop = FALSE],
    annotation = Annotation(atac)
  )
})

meta <- do.call(rbind, lapply(parts, "[[", "meta"))
ids <- as.character(rownames(meta))
rownames(meta) <- ids
rna_counts <- do.call(cbind, lapply(parts, "[[", "rna_counts"))
rna_data <- do.call(cbind, lapply(parts, "[[", "rna_data"))
stopifnot(!anyDuplicated(ids), identical(as.character(colnames(rna_counts)), ids),
          identical(as.character(colnames(rna_data)), ids), all(grepl("#", ids)),
          all(is.finite(meta$nCount_ATAC)), all(meta$nCount_ATAC >= 0))
colnames(rna_counts) <- colnames(rna_data) <- ids

# Count fragments at the same CRE across all ages
ids_by_library <- split(ids, sub("#.*$", "", ids))

frags <- if (reuse) cache$frags else lapply(names(ids_by_library), function(lib) {
  message("Attaching fragment library ", lib)
  lib_ids <- ids_by_library[[lib]]
  CreateFragmentObject(
    path = file.path(frag_dir, paste0(lib, "_fragments.tsv.gz")),
    cells = setNames(sub("^[^#]+#", "", lib_ids), lib_ids),
    validate.fragments = FALSE,
    verbose = FALSE
  )
})

if (!reuse) saveRDS(list(parts=parts, frags=frags), "S7_raw_subset.rds")
atac_counts <- FeatureMatrix(fragments = frags, features = cre_gr, cells = ids[seq_along(ids)],
                             verbose = FALSE)
stopifnot(nrow(atac_counts) == length(settings), all(ids %in% colnames(atac_counts)))
keys <- vapply(settings, function(x) paste(x$chr, x$cre[1], x$cre[2], sep = "-"), character(1))
print(rownames(atac_counts))
stopifnot(all(keys %in% rownames(atac_counts)))
atac_counts <- atac_counts[keys, ids, drop = FALSE]
stopifnot(ncol(atac_counts) == length(ids), all(colnames(atac_counts) == ids))
colnames(atac_counts) <- ids

fib <- paste0(c("SERPINE2", "CA10", "NCAM2", "SPP1", "NRG1",
                "GPM6A", "THSD4", "NDST4", "GPC3"), "+ Fib")
cols <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  fib
)
meta$fib_s7 <- factor(meta$subtype, levels = paste0("Mesenchymal_", 0:8), labels = fib)
if (anyNA(meta$fib_s7)) stop("Some subtypes cannot be mapped to Mesenchymal_0 through Mesenchymal_8")
by_group <- split(seq_along(ids), meta$fib_s7, drop = TRUE)
anno <- parts[[1]]$annotation
if (!all(pairs$target %in% anno$gene_name)) {
  anno <- GetGRangesFromEnsDb(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, verbose = FALSE)
}
anno <- anno[anno$gene_name %in% pairs$target]
if (!all(as.character(GenomicRanges::seqnames(cre_gr)) %in% GenomeInfoDb::seqlevels(anno))) {
  GenomeInfoDb::seqlevelsStyle(anno) <- "UCSC"
}
GenomeInfoDb::genome(anno) <- NA_character_
stopifnot(all(pairs$target %in% anno$gene_name))
rna_assay <- SeuratObject::CreateAssay5Object(counts = rna_counts)
LayerData(rna_assay, layer = "data") <- rna_data
sn_s7 <- CreateSeuratObject(counts = rna_assay, assay = "RNA", meta.data = meta)

sn_s7[["ATAC"]] <- CreateChromatinAssay(
  counts = atac_counts,
  ranges = cre_gr,
  fragments = frags,
  annotation = anno,
  min.cells = 0,
  min.features = 0
)

# Normalize coverage by total ATAC depth
sn_s7$nCount_ATAC <- meta[colnames(sn_s7), "nCount_ATAC"]
DefaultAssay(sn_s7) <- "ATAC"
z <- colnames(sn_s7[["ATAC"]])
print(c(length(ids),length(z), length(setdiff(ids,z)),length(setdiff(z,ids))))
print(all.equal(z,ids))
stopifnot(length(z) == length(ids), all(z == ids), nrow(sn_s7[[]]) == length(ids),
          all(rownames(sn_s7[[]]) == ids))

print(table(meta$age, meta$fib_s7))
saveRDS(list(sn_s7=sn_s7, settings=settings, cols=cols, fib=fib), file.path(out_dir, "S7_inputs.rds"))
message("INPUTS_READY")
