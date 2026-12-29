summarize_motifs <- function(tab, levels_ct) {
  sig <- tab |>
    dplyr::filter(mlog10Padj >= -log10(0.05), Enrichment > 1) |>
    dplyr::mutate(TF = sub("_[0-9]+$", "", feature)) |>
    dplyr::group_by(Group, TF) |>
    dplyr::summarise(Enrichment = max(Enrichment), mlog10Padj = max(mlog10Padj), .groups = "drop")
  if (!nrow(sig)) stop("No enriched motifs passed the thresholds.")
  classes <- sig |>
    dplyr::group_by(TF) |>
    dplyr::summarise(n_Group = dplyr::n_distinct(Group),
                     Groups = paste(levels_ct[levels_ct %in% Group], collapse = ", "),
                     dominant_Group = Group[which.max(mlog10Padj)],
                     evidence_ratio = max(mlog10Padj) / sort(mlog10Padj, decreasing = TRUE)[2],
                     .groups = "drop") |>
    dplyr::mutate(TF_type = dplyr::case_when(
      n_Group == 1 ~ "Cell-specific", evidence_ratio >= 3 ~ "Group-specific", TRUE ~ "Common"))
  selected <- classes[classes$TF_type != "Common", ]
  # Preserve the source ordering, with multi-group labels after single groups.
  tf <- selected$TF[order(match(selected$Groups, levels_ct), selected$TF)]
  mat <- matrix(0, nrow(classes), length(levels_ct), dimnames = list(classes$TF, levels_ct))
  mat[cbind(match(sig$TF, classes$TF), match(sig$Group, levels_ct))] <- sig$Enrichment
  list(classes = classes, all = mat, specific = mat[tf, , drop = FALSE])
}

enrich_linked <- function(proj) {
  anno <- readRDS(file.path(out, "linked_ccres.rds"))$annotation
  anno <- anno[!is.na(anno$Group), , drop = FALSE]
  if (!all(anno$Group %in% groups)) stop("Check Group values in the ArchR peak set.")
  peaks <- getPeakSet(proj)
  idx <- match(anno$peak_id, peak_ids(peaks))
  stopifnot(length(idx) > 0, !anyNA(idx))
  sets <- split(idx, factor(anno$Group, levels = groups), drop = TRUE)
  matches <- getMatches(ArchRProj = proj, name = "Motif_cisbp")
  bg <- getBgdPeaks(ArchRProj = proj, nIterations = 50, w = 0.1, binSize = 50,
                    seed = 1234, method = "chromVAR", force = FALSE)
  tab <- dplyr::bind_rows(lapply(names(sets), function(g) {
    r <- customEnrichment(ranges = peaks[unique(sets[[g]])], matches = matches, bgdPeaks = bg)
    data.frame(as.data.frame(r), Group = g)
  }))
  write.csv(tab, file.path(out, "motif_tests.csv"), row.names = FALSE)
  result <- summarize_motifs(tab, groups)
  write.csv(result$classes, file.path(out, "tf_classes.csv"), row.names = FALSE)
  saveRDS(result, file.path(out, "motifs.rds"))
}
