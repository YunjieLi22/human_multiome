# Mesenchymal analysis | Render S7 tracks using genomic coordinates to align the prepared signals.
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)

set.seed(42)
inputs <- readRDS("S7_inputs.rds")
sn_s7 <- inputs$sn_s7
fib <- inputs$fib
cols <- inputs$cols
meta <- sn_s7[[]]
by_group <- split(seq_len(nrow(meta)), meta$fib_s7, drop = TRUE)
atac_counts <- LayerData(sn_s7, assay = "ATAC", layer = "counts")
stopifnot(ncol(atac_counts) == nrow(meta), all(colnames(atac_counts) == rownames(meta)), length(by_group) == 9)
print(rownames(atac_counts))
# Match raw fragment counts by coordinates
check_counts <- FeatureMatrix(fragments = Fragments(sn_s7[["ATAC"]]),
  features = GenomicRanges::granges(sn_s7[["ATAC"]]), cells = colnames(atac_counts)[seq_len(ncol(atac_counts))],
  verbose = FALSE)
stopifnot(all(check_counts[rownames(atac_counts), colnames(atac_counts)] == atac_counts))

# Plot ATAC tracks, gene structure, TF expression and motif
plot_s7 <- function(region, tf, focus, cre, motifs, motif_source) {
  coverage <- CoveragePlot(
    sn_s7, region = region, assay = "ATAC", group.by = "fib_s7",
    annotation = FALSE, peaks = FALSE, links = FALSE
  )[[1]]

  stopifnot("group" %in% names(coverage$data), all(focus %in% coverage$data$group))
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
      labs(y = "Bits", title = paste(tf, TFBSTools::ID(pfm), motif_source))
  })
  wrap_plots(c(list(tracks), logos), ncol = 1, heights = c(5, rep(1, length(logos))))
}


draw_pair <- function(x) {
  tf <- x$tf
  target <- x$target
  prefix <- x$prefix
  chr <- x$chr
  cre <- x$cre
  region <- x$region
  key <- paste(chr, cre[1], cre[2], sep = "-")
  stopifnot(key %in% rownames(atac_counts))
  score <- do.call(rbind, lapply(names(by_group), function(g) {
    i <- by_group[[g]]
    depth <- sum(meta$nCount_ATAC[i])
    count <- sum(atac_counts[key, i])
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
  
  # Prefer human motifs and label mouse references when used
  for (taxid in c(9606, 10090)) {
    core <- TFBSTools::getMatrixSet(
      JASPAR2020::JASPAR2020,
      opts = list(collection = "CORE", species = taxid, all_versions = FALSE)
    )
    tf_names <- vapply(core, TFBSTools::name, character(1))
    motifs <- core[which(toupper(tf_names) == toupper(tf))]
    if (length(motifs)) break
  }
  motif_source <- if (taxid == 9606) "human" else "mouse"
  if (length(motifs)) {
    message(tf, " (", motif_source, ") motif: ", paste(vapply(motifs, TFBSTools::ID, character(1)), collapse = ", "))
  } else {
    warning("No human or mouse JASPAR2020 CORE match for ", tf, ", skipping logo")
  }
  
  p <- plot_s7(region, tf, focus, cre, motifs, motif_source)
  ggsave(paste0(prefix, ".pdf"), p, width = 9, height = 5 + length(motifs))
  ggsave(paste0(prefix, ".png"), p, width = 9, height = 5 + length(motifs), dpi = 130, bg = "white", device = "png", type = "cairo")
  data.frame(tf, target, cre = key, window = region, rank = x$rank, tss = x$tss,
             highlight = paste(focus, collapse = "; "), score_per_10k = max(score$score_per_10k),
             motif = paste(vapply(motifs, TFBSTools::ID, character(1)), collapse = ","),
             source = if (length(motifs)) motif_source else NA_character_)
}
results <- do.call(rbind, lapply(inputs$settings, draw_pair))
print(results)
write.csv(results, "S7_summary.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "sessionInfo.txt")
stopifnot(nrow(results) == length(inputs$settings), all(nzchar(results$motif)))
message("PLOTS_READY")
