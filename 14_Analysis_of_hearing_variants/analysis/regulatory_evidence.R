# Hearing-associated variants | Join peak links to subtype expression and accessibility summaries.
gene_key <- function(x, annotation) {
  mapping <- unique(annotation$genes[, .(gene_name, stable_id)])
  mapping <- mapping[, .(stable_id = if (uniqueN(stable_id) == 1L) stable_id[1L] else NA_character_),
                       by = gene_name]
  stable <- sub("\\.[0-9]+$", "", x)
  i <- match(x, mapping$gene_name)
  fifelse(grepl("^ENSG[0-9]+$", stable) & stable %chin% annotation$genes$stable_id,
          stable, mapping$stable_id[i])
}

summarize_signal <- function(path) {
  d <- read_tsv(path)
  d[n_cells >= 20, .(replicates_measured = .N,
                      replicates_detected = sum(detection_fraction >= .05),
                      median_signal_per_million = median(signal_per_million),
                      median_detection_fraction = median(detection_fraction)),
    by = .(feature, subtype, replicate_type)]
}

load_regulatory_inputs <- function(legacy, project, work, annotation) {
  read_hit <- function(name, columns) read_tsv(file.path(legacy, "03_overlap", paste0(name, ".tsv.gz")),
                                                select = columns)
  common <- c("variant_key", "chr", "span_start", "span_end", "region", "raw_region",
              "start1", "end1", "start2", "end2", "source_row")
  p2 <- read_hit("p2g", c(common, "target_gene", "p2g_correlation", "p2g_fdr"))
  # Require both positive association and statistical support for each retained P2G link.
  p2 <- p2[p2g_correlation > .25 & p2g_fdr < .05]
  direct <- read_hit("scenicplus_direct", c(common, "target_gene", "TF", "eregulon", "is_extended",
                                            "rho_R2G", "importance_R2G", "rho_TF2G", "importance_TF2G",
                                            "triplet_rank", "regulation"))
  if (any(direct$is_extended %in% TRUE)) stop("Unexpected extended records in direct input")
  for (edges in list(p2, direct)) {
    edges[, target_gene_key := gene_key(target_gene, annotation)]
    edges[, `:=`(stable_start = pmax(start1, start2), stable_end = pmin(end1, end2))]
  }
  direct[, tf_gene_key := gene_key(TF, annotation)]
  direct[, edge_sign := paste(fcase(rho_TF2G > 0, "+", rho_TF2G < 0, "-", default = "?"),
                             fcase(rho_R2G > 0, "+", rho_R2G < 0, "-", default = "?"), sep = "/")]
  ccre <- read_hit("celltype_ccre", c(common, "subtype", "ccre_type", "nearest_gene"))
  ct <- unique(ccre[, .(variant_key, raw_region, subtype, ccre_type, nearest_gene)])
  ccre <- unique(ccre[, .(variant_key, chr, subtype, ccre_start = pmax(start1, start2),
                          ccre_end = pmin(end1, end2))])
  atac <- summarize_signal(file.path(work, "atac_donor.tsv.gz"))
  # AnnData feature coordinates are BED half-open.
  fields <- tstrsplit(atac$feature, "[:-]")
  stopifnot(length(fields) == 3L, !anyNA(suppressWarnings(as.integer(fields[[2]]))))
  atac[, c("atac_chr", "atac_start", "atac_end") := .(fields[[1]], as.integer(fields[[2]]) + 1L, as.integer(fields[[3]]))]
  atac[, region := paste0(atac_chr, ":", atac_start, "-", atac_end)]
  atac[, openness := fcase(replicates_measured < 2L, "insufficient_replicates",
                           replicates_detected >= 2L, "detected", default = "below_detection_rule")]
  rna <- summarize_signal(file.path(work, "rna_donor.tsv.gz"))
  rna[, gene := gene_key(feature, annotation)]
  rna <- rna[!is.na(gene), .(expressed = any(replicates_detected >= 2L),
                              expression_measured = any(replicates_measured >= 2L),
                              expression_signal = max(median_signal_per_million)), by = .(gene, subtype)]
  a <- read_xlsx(file.path(project, "data/reh_scenicplus_output/SCENICplus_heatmap_data.xlsx"), "Long_format")
  auc <- a[!is.na(eRegulon_name), .(gene_auc = max_num(direct_gene_based_AUC),
                                    region_auc = max_num(direct_region_based_AUC)),
           by = .(eregulon = eRegulon_name, subtype = trimws(get("scRNA_counts:subtype")))]
  write_table(atac, file.path(work, "results/atac_by_subtype.tsv.gz"))
  audit <- rbindlist(list(
    unique(direct[, .(source_row, rho_R2G, edge_sign)])[,
      .(source = "direct", unit = "original_edge_with_stable_hit", category = edge_sign, count = .N), by = edge_sign][, !"edge_sign"],
    direct[, .(source = "direct", unit = "variant_expanded_connection", category = edge_sign, count = .N),
           by = edge_sign][, !"edge_sign"],
    unique(ct[, .(raw_region, ccre_type)])[,
      .(source = "cCRE", unit = "raw_peak_with_stable_hit", category = ccre_type, count = .N),
      by = ccre_type][, !"ccre_type"],
    unique(ct[, .(variant_key, raw_region, ccre_type)])[,
      .(source = "cCRE", unit = "unique_variant_peak_hit", category = ccre_type, count = .N),
      by = ccre_type][, !"ccre_type"]
  ))
  write_table(audit, file.path(work, "results/input_distribution_audit.tsv"))
  peak_hits <- function(edges, method) {
    unique(edges[, .(region, variant_key)])[, .(source = method, unique_alleles = .N), by = region]
  }
  peak_density <- rbindlist(list(peak_hits(p2, "p2g"), peak_hits(direct, "direct"),
                                peak_hits(ccre[, .(variant_key, region = paste(chr, ccre_start, ccre_end, sep = ":"))], "cCRE")))
  write_table(peak_density, file.path(work, "results/peak_variant_density.tsv.gz"))
  list(p2g = p2, direct = direct, ccre_exact = ct, ccre = ccre, atac = atac, rna = rna, auc = auc,
       subtypes = sort(unique(atac$subtype)))
}

annotate_branch <- function(edges, reg, variant, method) {
  signal <- reg$atac[, .(region, atac_region = feature, subtype, replicate_type, replicates_measured, replicates_detected,
                          median_signal_per_million, median_detection_fraction, openness)]
  exact <- merge(edges, signal, by = "region", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
  exact[, atac_match := fifelse(is.na(atac_region), "unmeasured", "exact")]
  unmatched <- unique(exact[atac_match == "unmeasured", .(chr, region, stable_start, stable_end)])
  if (nrow(unmatched)) {
    amap <- unique(reg$atac[atac_chr %chin% unmatched$chr,
                           .(atac_chr, atac_start, atac_end, atac_id = region)])
    pairs <- findOverlaps(gr(unmatched$chr, unmatched$stable_start, unmatched$stable_end),
                          gr(amap$atac_chr, amap$atac_start, amap$atac_end))
    mapping <- cbind(unmatched[queryHits(pairs), .(region, stable_start, stable_end)], amap[subjectHits(pairs)])
    mapping[, `:=`(atac_overlap_start = pmax(stable_start, atac_start), atac_overlap_end = pmin(stable_end, atac_end))]
    mapping <- mapping[(atac_overlap_end - atac_overlap_start + 1L) /
      pmin(stable_end - stable_start + 1L, atac_end - atac_start + 1L) >= .5,
      .(region, atac_id, atac_overlap_start, atac_overlap_end)]
    proxies <- merge(edges, mapping, by = "region", allow.cartesian = TRUE, sort = FALSE)
    proxies <- proxies[pmax(span_start, atac_overlap_start) <= pmin(span_end, atac_overlap_end)]
    proxies <- merge(proxies, signal, by.x = "atac_id", by.y = "region", allow.cartesian = TRUE, sort = FALSE)
    proxies[, atac_match := "overlapping_measurement"]
    proxies[, detected_rank := openness == "detected"]
    setorder(proxies, -detected_rank, -replicates_detected, -median_detection_fraction, atac_region)
    proxies <- unique(proxies, by = c("variant_key", "source_row", "subtype"))
    proxies[, detected_rank := NULL]
    unused <- exact[atac_match == "unmeasured"][!proxies, on = .(variant_key, source_row)]
    exact <- rbindlist(list(exact[atac_match != "unmeasured"], unused))
    out <- rbindlist(list(exact, proxies), use.names = TRUE, fill = TRUE)
  } else {
    out <- exact
  }
  out[, difference_open := FALSE]
  if (method == "p2g") {
    diff <- unique(reg$ccre_exact[variant_key %chin% edges$variant_key,
                                 .(variant_key, raw_region, subtype, difference_open = TRUE)])
    labels <- diff[!out, on = .(variant_key, raw_region, subtype)]
    out[diff, on = .(variant_key, raw_region, subtype), difference_open := TRUE]
    extra <- merge(edges, labels, by = c("variant_key", "raw_region"), allow.cartesian = TRUE, sort = FALSE)
    out <- rbindlist(list(out, extra), fill = TRUE, use.names = TRUE)
  } else {
    cc <- reg$ccre[chr %in% edges$chr]
    diff <- merge(unique(edges[, .(variant_key, region, stable_start, stable_end, span_start, span_end)]),
                  cc[, !"chr"], by = "variant_key", allow.cartesian = TRUE, sort = FALSE)
    diff <- unique(diff[pmax(stable_start, ccre_start, span_start) <= pmin(stable_end, ccre_end, span_end),
                        .(variant_key, region, subtype, difference_open = TRUE)])
    missing <- diff[!out, on = .(variant_key, region, subtype)]
    out[diff, on = .(variant_key, region, subtype), difference_open := TRUE]
    extra <- merge(edges, missing, by = c("variant_key", "region"), allow.cartesian = TRUE, sort = FALSE)
    out <- rbindlist(list(out, extra), fill = TRUE, use.names = TRUE)
    out[reg$auc, on = .(eregulon, subtype), c("gene_auc", "region_auc") := .(i.gene_auc, i.region_auc)]
    out[reg$rna, on = .(tf_gene_key = gene, subtype),
        c("tf_expressed", "tf_expression_measured", "tf_expression_signal") :=
          .(i.expressed, i.expression_measured, i.expression_signal)]
  }
  out[is.na(openness), openness := "unmeasured"]
  out[is.na(atac_match), atac_match := "unmeasured"]
  out[, difference_open := difference_open %in% TRUE]
  out[reg$rna, on = .(target_gene_key = gene, subtype),
      c("target_expressed", "target_expression_measured", "target_expression_signal") :=
        .(i.expressed, i.expression_measured, i.expression_signal)]
  if (uniqueN(out, by = c("variant_key", "source_row")) != nrow(edges)) stop("Annotation lost branch records")
  include <- c("variant_key", "hearing_status", "hearing_disease", "clinical_class", "hearing_rcv",
               "hearing_review", "coding_or_splice", "splice_status", "splice_delta", "strict_noncoding",
               "variant_type", "popmax_af", "popmax_an", "frequency_status", "candidate_group")
  merge(out, variant[, ..include], by = "variant_key", all.x = TRUE, sort = FALSE)
}

join_direct_p2g <- function(p, s) {
  keys <- c("variant_key", "target_gene_key")
  p <- p[!is.na(target_gene_key), .(variant_key, target_gene_key, p2g_source_row = source_row,
       p2g_region = region, p2g_start = start1, p2g_end = end1, p2g_stable_start = stable_start,
       p2g_stable_end = stable_end, p2g_correlation, p2g_fdr)]
  s <- s[!is.na(target_gene_key)]
  out <- merge(unique(p), s, by = keys, allow.cartesian = TRUE, sort = FALSE)
  out[, `:=`(common_start = pmax(p2g_stable_start, stable_start), common_end = pmin(p2g_stable_end, stable_end))]
  out <- out[pmax(common_start, span_start) <= pmin(common_end, span_end)]
  out[, `:=`(intersection_bp = pmin(p2g_end, end1) - pmax(p2g_start, start1) + 1L,
             p2g_width = p2g_end - p2g_start + 1L, scenic_width = end1 - start1 + 1L)]
  out[, `:=`(p2g_fraction = intersection_bp / p2g_width, scenic_fraction = intersection_bp / scenic_width,
             shorter_fraction = intersection_bp / pmin(p2g_width, scenic_width),
             direction = fcase(rho_R2G > 0, "concordant", rho_R2G < 0, "discordant", default = "unknown"))]
  out[, overlap_class := fcase(p2g_start == start1 & p2g_end == end1, "exact",
                               shorter_fraction == 1, "shorter_peak_contained",
                               shorter_fraction >= .5, "high_shorter_peak_overlap", default = "local_overlap")]
  out[, p2g_peaks_per_direct := uniqueN(p2g_region), by = .(variant_key, target_gene_key, region, source_row)]
  out[, joint_priority := shorter_fraction >= .5 & direction == "concordant"]
  out
}

build_branches <- function(reg, evidence, annotation, ch, output) {
  raw_p <- reg$p2g[chr == ch]
  raw_s <- reg$direct[chr == ch]
  p <- annotate_branch(raw_p, reg, evidence, "p2g")
  s <- annotate_branch(raw_s, reg, evidence, "direct")
  j <- join_direct_p2g(raw_p, s)
  if (nrow(j)) {
    pt <- unique(p[, .(variant_key, p2g_source_row = source_row, subtype, p2g_openness = openness,
                        p2g_difference_open = difference_open)])
    j <- merge(j, pt, by = c("variant_key", "p2g_source_row", "subtype"), all.x = TRUE, sort = FALSE)
  }
  branches <- list(p2g = p, scenicplus_direct = s, joint_direct = j)
  for (branch in names(branches)) {
    b <- branches[[branch]]
    write_table(b, file.path(output, paste0(branch, ".tsv.gz")))
    b[, subtype_support := (openness == "detected" | difference_open) & target_expressed %in% TRUE]
    if ("joint_priority" %in% names(b)) {
      setorder(b, -joint_priority, -subtype_support, -shorter_fraction, -importance_R2G)
    } else if ("importance_R2G" %in% names(b)) {
      setorder(b, -subtype_support, -importance_R2G, -importance_TF2G)
    } else {
      setorder(b, -subtype_support, p2g_fdr, -p2g_correlation)
    }
    for (group in c("known_hearing_loss", "exploratory")) {
      write_table(b[candidate_group == group & subtype_support],
                  file.path(output, paste0(branch, "_", group, ".tsv.gz")))
    }
    write_table(b[strict_noncoding & clinical_class %chin% c("VUS", "conflicting", "unclassified") &
                  frequency_status %chin% c("rare_lt_0.001", "lt_0.01") & subtype_support],
                file.path(output, paste0(branch, "_exploratory_af_sensitivity.tsv.gz")))
  }
  branches
}
