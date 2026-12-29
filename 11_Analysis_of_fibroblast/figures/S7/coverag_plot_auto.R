# Mesenchymal analysis | Prepare locus views for a specified TF and target gene.
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)

root <- Sys.getenv("MESENCHYMAL_WORKDIR")
frag_dir <- Sys.getenv("MESENCHYMAL_FRAGMENTS")
out_dir <- file.path(root, "figures7gh")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ages_keep <- c("pcw11", "pcw14", "pcw16")
# Choose the TF and target
tf <- "KLF6"
target <- "GPC3"

scdir <- file.path(root, "scenic/combined/scenicplus_outs")
prefix <- file.path(out_dir, paste0("S7_auto_", tf, "_", target))
reg <- read.delim(file.path(scdir, "eRegulon_direct.tsv"))
hits <- reg[reg$TF == tf & reg$Gene == target & is.finite(reg$triplet_rank), ]
if (!nrow(hits)) stop("No matching direct CRE for ", tf, " -> ", target)
hits <- hits[order(hits$triplet_rank, hits$Region), ]
write.csv(hits, paste0(prefix, "_candidates.csv"), row.names = FALSE)

# Convert the BED start to one-based coordinates
loc <- strsplit(hits$Region[1], "[:-]")[[1]]
chr <- loc[1]
cre <- c(as.numeric(loc[2]) + 1, as.numeric(loc[3]))
cre_gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(cre[1], cre[2]))
ann <- read.delim(file.path(scdir, "genome_annotation.tsv"))
tss <- ann$Transcription_Start_Site[ann$Gene == target & ann$Chromosome == chr]
tss <- tss[is.finite(tss)]
if (!length(tss)) stop("No target TSS on the same chromosome")
tss <- tss[which.min(abs(tss - mean(cre)))]
region <- sprintf("%s-%d-%d", chr, max(1, min(tss, cre) - 10000), max(tss, cre) + 10000)
message("CRE: ", hits$Region[1], "  Window ", region)

# Match human CORE motifs and retain the latest versions
core <- TFBSTools::getMatrixSet(
  JASPAR2020::JASPAR2020,
  opts = list(collection = "CORE", species = 9606, all_versions = FALSE)
)
tf_names <- vapply(core, TFBSTools::Name, character(1))
motifs <- core[which(toupper(tf_names) == toupper(tf))]
if (length(motifs)) {
  message(tf, " motif: ", paste(vapply(motifs, TFBSTools::ID, character(1)), collapse = ", "))
} else {
  warning("No exact human JASPAR2020 CORE match for ", tf, ", skipping logo")
}

# Extract matrices and metadata by age
parts <- lapply(c(11L, 14L, 16L), function(w) {
  message("Reading mesenchymal_", w, ".rds")
  sn <- readRDS(file.path(root, "data", sprintf("mesenchymal_%d.rds", w)))

  meta <- sn[[]]
  meta <- meta[tolower(as.character(meta$age)) %in% ages_keep,
               c("age", "sample", "subtype", "nCount_ATAC"), drop = FALSE]
  cells <- rownames(meta)

  rna <- sn[["RNA"]]
  atac <- sn[["ATAC"]]
  if (!tf %in% rownames(rna)) stop("RNA missing ", tf, ", PCW", w)
  list(
    meta = meta,
    rna_counts = LayerData(rna, layer = "counts")[tf, cells, drop = FALSE],
    rna_data = LayerData(rna, layer = "data")[tf, cells, drop = FALSE],
    annotation = Annotation(atac)
  )
})

meta <- do.call(rbind, lapply(parts, "[[", "meta"))
ids <- rownames(meta)
rna_counts <- do.call(cbind, lapply(parts, "[[", "rna_counts"))
rna_data <- do.call(cbind, lapply(parts, "[[", "rna_data"))
stopifnot(!anyDuplicated(ids), identical(colnames(rna_counts), ids),
          identical(colnames(rna_data), ids), all(grepl("#", ids)),
          all(is.finite(meta$nCount_ATAC)), all(meta$nCount_ATAC >= 0))

# Count fragments in the same CRE across ages
ids_by_library <- split(ids, sub("#.*$", "", ids))

frags <- lapply(names(ids_by_library), function(lib) {
  message("Attaching fragment library ", lib)
  lib_ids <- ids_by_library[[lib]]
  CreateFragmentObject(
    path = file.path(frag_dir, paste0(lib, "_fragments.tsv.gz")),
    cells = setNames(sub("^[^#]+#", "", lib_ids), lib_ids),
    validate.fragments = FALSE,
    verbose = FALSE
  )
})

atac_counts <- FeatureMatrix(fragments = frags, features = cre_gr, cells = ids,
                             keep_all_features = TRUE, verbose = FALSE)
stopifnot(nrow(atac_counts) == 1, all(ids %in% colnames(atac_counts)))
atac_counts <- atac_counts[, ids, drop = FALSE]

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
score <- do.call(rbind, lapply(names(by_group), function(g) {
  i <- by_group[[g]]
  depth <- sum(meta$nCount_ATAC[i])
  count <- sum(atac_counts[1, i])
  if (depth <= 0) stop(g, " has zero ATAC depth")
  data.frame(group = g, cells = length(i), CRE_counts = count,
             ATAC_depth = depth, score_per_10k = 1e4 * count / depth)
}))
score <- score[order(-score$score_per_10k), ]
score$highlight <- score$score_per_10k == max(score$score_per_10k) & score$CRE_counts > 0
score$region_1based <- paste(chr, cre[1], cre[2], sep = "-")
write.csv(score, paste0(prefix, "_scores.csv"), row.names = FALSE)
print(score)
focus <- score$group[score$highlight]
if (!length(focus)) stop("All CRE counts are zero. Check fragments and barcodes.")
message("Highlighted subtypes - ", paste(focus, collapse = ", "))

# Build a compact object and read coverage from fragments
anno <- parts[[1]]$annotation
if (!all(target %in% anno$gene_name)) {
  anno <- GetGRangesFromEnsDb(
    EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, verbose = FALSE
  )
}
anno <- anno[anno$gene_name %in% target]
if (!chr %in% GenomeInfoDb::seqlevels(anno)) {
  GenomeInfoDb::seqlevelsStyle(anno) <- "UCSC"
}
if (!any(as.character(GenomicRanges::seqnames(anno)) == chr)) {
  stop("Target annotation and CRE chromosomes differ for ", target)
}
GenomeInfoDb::genome(anno) <- NA_character_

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

# Normalize by full ATAC depth
sn_s7$nCount_ATAC <- meta[colnames(sn_s7), "nCount_ATAC"]
DefaultAssay(sn_s7) <- "ATAC"
stopifnot(identical(colnames(sn_s7[["ATAC"]]), ids))

# Plot coverage, gene structure, expression and motif
plot_s7 <- function(region, tf, focus, cre, motifs) {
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

  if (!length(motifs)) return(tracks)
  logos <- lapply(seq_along(motifs), function(i) {
    pfm <- motifs[[i]]
    ggseqlogo::ggseqlogo(as(pfm, "matrix"), method = "bits", seq_type = "dna") +
      labs(y = "Bits", title = paste(tf, TFBSTools::ID(pfm)))
  })
  wrap_plots(c(list(tracks), logos), ncol = 1, heights = c(5, rep(1, length(logos))))
}

p <- plot_s7(region, tf, focus, cre, motifs)
ggsave(paste0(prefix, ".pdf"), p, width = 9, height = 5 + length(motifs))
print(p)
