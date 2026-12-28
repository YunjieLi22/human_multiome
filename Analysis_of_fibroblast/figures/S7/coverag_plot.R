# Mesenchymal analysis | Compare RNA and chromatin accessibility at selected loci across ages.
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)

root <- Sys.getenv("MESENCHYMAL_WORKDIR")
frag_dir <- Sys.getenv("MESENCHYMAL_FRAGMENTS")
out_dir <- file.path(root, "figures7gh")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ages_keep <- c("pcw11", "pcw14", "pcw16")
tfs <- c("CREB5", "KLF6")
targets <- c("TNC", "GPC3")

regions <- c(G = "chr9-115100000-115140000",
             H = "chrX-133970000-134000000")
windows <- StringToGRanges(unname(regions))

# Extract plotting matrices and metadata at each age
parts <- lapply(c(11L, 14L, 16L), function(w) {
  message("Reading mesenchymal_", w, ".rds")
  sn <- readRDS(file.path(root, "data", sprintf("mesenchymal_%d.rds", w)))
  
  meta <- sn[[]]
  meta <- meta[tolower(as.character(meta$age)) %in% ages_keep,
               c("age", "sample", "subtype", "nCount_ATAC"), drop = FALSE]
  cells <- rownames(meta)
  
  rna <- sn[["RNA"]]
  atac <- sn[["ATAC"]]
  ranges <- GenomicRanges::granges(atac)
  keep <- IRanges::overlapsAny(ranges, windows, ignore.strand = TRUE)
  peaks <- rownames(atac)[keep]
  
  list(
    meta = meta,
    rna_counts = LayerData(rna, layer = "counts")[tfs, cells, drop = FALSE],
    rna_data = LayerData(rna, layer = "data")[tfs, cells, drop = FALSE],
    atac_counts = LayerData(atac, layer = "counts")[peaks, cells, drop = FALSE],
    ranges = ranges[keep],
    annotation = Annotation(atac)
  )
})

# Join matrices by cell ID
meta <- do.call(rbind, lapply(parts, "[[", "meta"))
cell_ids <- rownames(meta)

rna_counts <- do.call(cbind, lapply(parts, "[[", "rna_counts"))
rna_data <- do.call(cbind, lapply(parts, "[[", "rna_data"))

ref <- parts[[1]]
peaks <- rownames(ref$atac_counts)
atac_counts <- do.call(cbind, lapply(parts, function(x) {
  x$atac_counts[peaks, , drop = FALSE]
}))

stopifnot(
  identical(colnames(rna_counts), cell_ids),
  identical(colnames(rna_data), cell_ids),
  identical(colnames(atac_counts), cell_ids)
)

anno <- ref$annotation
if (!all(targets %in% anno$gene_name)) {
  anno <- GetGRangesFromEnsDb(
    EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, verbose = FALSE
  )
}
anno <- anno[anno$gene_name %in% targets]
if (!all(c("chr9", "chrX") %in% GenomeInfoDb::seqlevels(anno))) {
  GenomeInfoDb::seqlevelsStyle(anno) <- "UCSC"
}
GenomeInfoDb::genome(anno) <- NA_character_

rna_assay <- SeuratObject::CreateAssay5Object(
  counts = rna_counts, data = rna_data
)
sn_s7 <- CreateSeuratObject(counts = rna_assay, assay = "RNA", meta.data = meta)

sn_s7[["ATAC"]] <- CreateChromatinAssay(
  counts = atac_counts,
  ranges = ref$ranges,
  genome = GenomeInfoDb::seqinfo(ref$ranges),
  annotation = anno,
  min.cells = 0,
  min.features = 0
)

# Normalize by full ATAC depth
sn_s7$nCount_ATAC <- meta[colnames(sn_s7), "nCount_ATAC"]
DefaultAssay(sn_s7) <- "ATAC"
stopifnot(identical(colnames(sn_s7[["ATAC"]]), cell_ids))
print(table(sn_s7$age))

# Match fragments by sample and barcode
ids <- colnames(sn_s7)
ids_by_library <- split(ids, sub("#.*$", "", ids))

Fragments(sn_s7[["ATAC"]]) <- lapply(names(ids_by_library), function(lib) {
  message("Attaching fragment library ", lib)
  lib_ids <- ids_by_library[[lib]]
  CreateFragmentObject(
    path = file.path(frag_dir, paste0(lib, "_fragments.tsv.gz")),
    cells = setNames(sub("^[^#]+#", "", lib_ids), lib_ids),
    validate.fragments = FALSE,
    verbose = FALSE
  )
})

fib <- paste0(c("SERPINE2", "CA10", "NCAM2", "SPP1", "NRG1",
                "GPM6A", "THSD4", "NDST4", "GPC3"), "+ Fib")
cols <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  fib
)
sn_s7$fib_s7 <- factor(sn_s7$subtype,
                       levels = paste0("Mesenchymal_", 0:8), labels = fib)

# Plot coverage, gene structure, expression and motif
plot_s7 <- function(region, tf, focus, cre, motif_id) {
  coverage <- CoveragePlot(
    sn_s7, region = region, assay = "ATAC", group.by = "fib_s7",
    annotation = FALSE, peaks = FALSE, links = FALSE
  )[[1]]
  
  band <- data.frame(group = factor(focus, levels = fib),
                     left = cre[1], right = cre[2])
  coverage <- coverage +
    geom_rect(
      data = band, aes(xmin = left, xmax = right),
      ymin = 0, ymax = Inf, inherit.aes = FALSE,
      fill = "#E661A5", alpha = 0.28
    ) +
    scale_fill_manual(values = cols) +
    labs(title = sub("-", ":", region), y = NULL)
  
  gene <- AnnotationPlot(sn_s7[["ATAC"]], region = region)
  expr <- ExpressionPlot(sn_s7, features = tf, assay = "RNA",
                         group.by = "fib_s7", slot = "data") &
    scale_fill_manual(values = cols) &
    labs(x = tf) &
    theme(axis.title.x = element_text())
  
  tracks <- CombineTracks(
    list(coverage, gene), expression.plot = expr,
    heights = c(10, 2), widths = c(5, 1)
  )
  
  pfm <- TFBSTools::getMatrixByID(JASPAR2020::JASPAR2020, ID = motif_id)
  if (tf == "CREB5") pfm <- TFBSTools::reverseComplement(pfm)
  logo <- ggseqlogo::ggseqlogo(as(pfm, "matrix"), method = "bits",
                               seq_type = "dna") +
    labs(y = paste(tf, "motif (bits)"))
  
  wrap_plots(tracks, logo, ncol = 1, heights = c(5, 1))
}

# Highlight the one-based SCENIC+ candidate peak
p_g <- plot_s7(regions[["G"]], "CREB5", "SERPINE2+ Fib",
               c(115132422, 115133390), "MA0840.1")
p_h <- plot_s7(regions[["H"]], "KLF6", "GPC3+ Fib",
               c(133985287, 133986244), "MA1517.1")

ggsave(file.path(out_dir, "FigS7G_CREB5_TNC.pdf"), p_g, width = 9, height = 6)
ggsave(file.path(out_dir, "FigS7H_KLF6_GPC3.pdf"), p_h, width = 9, height = 6)

print(p_g)
print(p_h)
