# Hearing-associated variants | Evaluate motif disruption for ranked variant groups.
options(error = function() {
  traceback()
  quit(save = "no", status = 1L)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript run_motifs.R PROJECT WORK")
project <- normalizePath(args[1])
work <- normalizePath(args[2])
results <- file.path(work, "results")
code_root <- Sys.getenv("GWAS_CODE_ROOT")
if (!nzchar(code_root)) stop("Set GWAS_CODE_ROOT")
source(file.path(code_root, "00_config.R"))
source(file.path(code_root, "01_prepare_variants.R"))
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))),
                 "enrichment.R"))
suppressPackageStartupMessages(library(motifbreakR))

read_group <- function(group) {
  files <- list.files(results, pattern = paste0("_", group, "\\.tsv\\.gz$"), recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("Run the three-branch analysis before motif scanning")
  rows <- lapply(files, function(path) {
    b <- read_tsv(path)
    b[, branch := sub(paste0("_", group, "\\.tsv\\.gz$"), "", basename(path))]
    if (!"TF" %in% names(b)) b[, TF := NA_character_]
    if (!"joint_priority" %in% names(b)) b[, joint_priority := FALSE]
    if (!"common_start" %in% names(b)) b[, `:=`(common_start = stable_start, common_end = stable_end)]
    b
  })
  dt <- rbindlist(rows, fill = TRUE)
  dt <- dt[branch != "joint_direct" | joint_priority %in% TRUE]
  dt <- dt[!is.na(subtype) & (is.na(TF) | tf_expressed %in% TRUE)]
  if (!nrow(dt)) return(dt)
  dt[, variant_key := as.character(variant_key)]
  dt[, branch_score := fifelse(branch == "p2g", p2g_correlation, importance_R2G)]
  setorder(dt, -branch_score, variant_key)
  dt[, .SD[variant_key %chin% head(unique(variant_key), 50L)], by = branch]
}

message_stage("Loading ranked candidates")
variants <- rbindlist(lapply(c("known_hearing_loss", "exploratory"), read_group), fill = TRUE)
if (!nrow(variants)) {
  write_table(data.table(status = "no_ranked_candidates"), file.path(results, "motif_scan_status.tsv"))
  quit(save = "no")
}
variants[, gdc_variant_type := variant_type]
variant_parts <- tstrsplit(variants$variant_key, ":", fixed = TRUE)
variants[, c("pos", "ref", "alt") := .(as.integer(variant_parts[[2]]), variant_parts[[3]], variant_parts[[4]])]
variants[, length_change := abs(nchar(ref) - nchar(alt))]
has_repeat <- function(allele) grepl("([ACGT]{1,6})\\1{3,}", allele, perl = TRUE)
variants[, low_complexity_flag := has_repeat(ref) | has_repeat(alt)]
variants[, motif_stratum := fcase(gdc_variant_type == "SNV", "SNV", length_change >= 50L, "long_indel",
       gdc_variant_type %chin% c("insertion", "deletion"), "short_indel", default = "complex_or_mnv")]
write_table(unique(variants[motif_stratum %chin% c("long_indel", "complex_or_mnv"),
                    .(variant_key, motif_stratum, length_change, low_complexity_flag)]),
            file.path(results, "motif_long_or_complex_review.tsv.gz"))
variants <- variants[motif_stratum %chin% c("SNV", "short_indel")]
if (!nrow(variants)) {
  write_table(data.table(status = "no_snv_or_short_indel"), file.path(results, "motif_scan_status.tsv"))
  quit(save = "no")
}

message_stage("Loading human motif matrices")
source(file.path(code_root, "motif_helpers.R"))
message_stage("Loading RNA TF evidence")
activity <- read_tsv(file.path(work, "rna_donor.tsv.gz"))
activity[, feature := toupper(feature)]
activity <- activity[feature %chin% motif_tf & n_cells >= 20 & detection_fraction >= .05,
                     .(n = uniqueN(replicate)), by = .(feature, subtype)][n >= 2L]
message_stage("Loading paired P2G candidates")
paired <- rbindlist(lapply(list.files(results, pattern = "^joint_direct\\.tsv\\.gz$", recursive = TRUE,
                                       full.names = TRUE), function(path) {
  read_tsv(path, select = c("variant_key", "p2g_source_row", "joint_priority"))[joint_priority %in% TRUE]
}))
if (nrow(paired)) {
  paired[, source_row := p2g_source_row]
  candidates <- variants[branch == "p2g"][!paired, on = .(variant_key, source_row)]
  variants <- rbindlist(list(variants[branch != "p2g"], candidates), use.names = TRUE)
}
if (!nrow(variants)) {
  write_table(data.table(status = "no_eligible_scan_context"), file.path(results, "motif_scan_status.tsv"))
  quit(save = "no")
}

scan <- function(d, matrices, background) {
  vars <- make_granges(d)
  fit <- motifbreakR(vars, pwmList = matrices, method = "log", filterp = TRUE,
                     threshold = 1e-4, show.neutral = TRUE, bkg = background,
                     BPPARAM = BiocParallel::SerialParam())
  empty <- data.table(variant_key = character(), TF = character(), pwm = character(), motif_start = integer(),
                      motif_end = integer(), strand = character(), alt_pos = character(), motif_pos = character(),
                      pct_ref = numeric(), pct_alt = numeric(), ref_match_p = numeric(), alt_match_p = numeric())
  if (!length(fit)) return(empty)
  fits <- mcols(fit)
  fg <- as.character(fits$SNP_id) %in% d[is_case == TRUE, variant_key]
  p <- if (any(fg)) tryCatch(calculatePvalue(fit[fg]), error = function(e) {
    warning(conditionMessage(e))
    NULL
  }) else NULL
  ref_match <- alt_match <- rep(NA_real_, length(fit))
  if (length(p)) {
    ref_field <- intersect(c("Refpvalue", "pValueRef"), names(mcols(p)))
    alt_field <- intersect(c("Altpvalue", "pValueAlt"), names(mcols(p)))
    if (length(ref_field)) ref_match[fg] <- as.numeric(mcols(p)[[ref_field[1L]]])
    if (length(alt_field)) alt_match[fg] <- as.numeric(mcols(p)[[alt_field[1L]]])
  }
  stringify <- function(name) {
    if (!name %in% names(fits)) return(rep(NA_character_, length(fit)))
    vapply(as.list(fits[[name]]), paste, collapse = ",", FUN.VALUE = character(1))
  }
  data.table(variant_key = as.character(fits$SNP_id), TF = toupper(as.character(fits$geneSymbol)),
      pwm = as.character(fits$providerId), motif_start = start(fit), motif_end = end(fit),
      strand = as.character(strand(fit)), alt_pos = stringify("altPos"), motif_pos = stringify("motifPos"),
      pct_ref = as.numeric(fits$pctRef), pct_alt = as.numeric(fits$pctAlt),
      ref_match_p = ref_match, alt_match_p = alt_match)
}

scan_group <- function(rows, pools, tested_regions) {
  first <- rows[1L]
  panel <- if (is.na(first$TF)) sort(unique(activity[subtype == first$subtype, feature])) else toupper(first$TF)
  matrices <- human[motif_tf %chin% panel]
  eligible <- pools[[if (is.na(first$TF)) "p2g" else "scenicplus_direct"]]
  width <- first$stable_end - first$stable_start + 1L
  fraction <- (first$pos - first$stable_start) / width
  x <- eligible[chr == first$chr & pos >= first$pos - 1e6 & pos <= first$pos + 1e6 &
      abs((pos - stable_start) / peak_width - fraction) <= .15 &
      peak_width >= width * .75 & peak_width <= width * 1.25 & !variant_key %chin% excluded_alleles]
  x <- unique(x[order(abs(pos - first$pos), region)], by = "variant_key")
  x <- x[nchar(ref) == nchar(first$ref) & nchar(alt) == nchar(first$alt)]
  x[, gc := local_gc(first$chr, pos)]
  case_gc <- local_gc(first$chr, first$pos)
  x <- x[is.finite(gc) & is.finite(case_gc) & abs(gc - case_gc) <= .05 &
           (has_repeat(ref) | has_repeat(alt)) == first$low_complexity_flag]
  if (first$motif_stratum == "SNV") x <- x[ref == first$ref & alt == first$alt]
  x <- x[order(variant_key)]
  if (nrow(x) > 999L) x <- x[sample.int(nrow(x), 999L)]
  status <- first[, .(variant_key, region, subtype, nominated_TF = TF, motif_stratum,
                       method = if (is.na(TF)) "p2g_scan" else "direct_TF_scan",
                       tested_pwms = length(matrices), matched_controls = nrow(x),
                       p_value = NA_real_, status = "no_calibration")]
  if (!length(matrices)) {
    status[, status := "no_pwm"]
    return(list(status = status, sites = NULL))
  }
  if (!nrow(x)) return(list(status = status, sites = NULL))
  flank <- Views(genome38[[first$chr]], start = pmax(1L, x$pos - 100L),
                 end = pmin(chr_length[[first$chr]], x$pos + 100L))
  counts <- colSums(letterFrequency(flank, letters = c("A", "C", "G", "T"))) + 1
  bg <- setNames(counts / sum(counts), c("A", "C", "G", "T"))
  x[, is_case := FALSE]
  alleles <- rbindlist(list(x[, .(chr, pos, ref, alt, variant_key, is_case, stable_start, stable_end)],
                     first[, .(chr, pos, ref, alt, variant_key, is_case = TRUE, stable_start, stable_end)]))
  hits <- scan(alleles, matrices, bg)
  hits[alleles, on = "variant_key", c("scan_start", "scan_end") := .(i.stable_start, i.stable_end)]
  hits <- hits[motif_start >= scan_start & motif_end <= scan_end]
  hits[, delta := pct_alt - pct_ref]
  hits[, impact := abs(delta)]
  foreground <- hits[variant_key == first$variant_key]
  case_score <- max(c(0, foreground$impact))
  controls <- hits[variant_key != first$variant_key, .(impact = max(impact)), by = variant_key]
  null_scores <- controls$impact[match(x$variant_key, controls$variant_key)]
  null_scores[is.na(null_scores)] <- 0
  if (nrow(x) >= 99L) {
    status[, `:=`(p_value = (1 + sum(null_scores >= case_score)) / (1 + nrow(x)), status = "calibrated")]
  }
  if (!nrow(foreground)) return(list(status = status, sites = NULL))
  foreground[, panel_maximum := impact == case_score]
  foreground[, effect_direction := fcase(ref_match_p <= 1e-4 & alt_match_p > 1e-4, "loss",
      alt_match_p <= 1e-4 & ref_match_p > 1e-4, "gain",
      delta > 0, "stronger", delta < 0, "weaker", default = "unchanged")]
  keys <- c("variant_key", "branch", "target_gene", "target_gene_key", "region", "subtype", "candidate_group",
            "common_start", "common_end", "rho_R2G", "rho_TF2G", "motif_stratum", "low_complexity_flag",
            "source_row", "p2g_source_row", "p2g_region", "eregulon")
  for (col in setdiff(keys, names(rows))) rows[, (col) := NA]
  sites <- merge(foreground, unique(rows[, ..keys]), by = "variant_key", allow.cartesian = TRUE)
  sites[, reference_anchor := first$pos]
  sites[, coordinate_status := fifelse(motif_stratum == "SNV", "reference_interval", "indel_projected_interval")]
  sites <- sites[motif_start >= common_start & motif_end <= common_end]
  sites[, ctx_region_support := NA]
  if (nrow(tested_regions)) {
    sites[tested_regions, on = .(TF, region), ctx_region_support := TRUE]
  }
  list(status = status, sites = sites)
}

motif_ctx <- file.path(work, "ctx_tf_regions.tsv.gz")
tested_regions <- if (file.exists(motif_ctx)) read_tsv(motif_ctx) else data.table()
pool <- function(branch) {
  t <- read_tsv(file.path(root, "03_overlap", paste0(branch, ".tsv.gz")),
                select = c("region", "variant_key", "chr", "pos", "ref", "alt", "start1", "end1", "start2", "end2"))
  t <- unique(t)
  t[, `:=`(stable_start = pmax(start1, start2), stable_end = pmin(end1, end2))]
  t[, peak_width := stable_end - stable_start + 1L]
  setkey(t, chr, pos)
  t
}
pools <- list(p2g = pool("p2g"), scenicplus_direct = pool("scenicplus_direct"))
excluded_alleles <- unique(variants$variant_key)
variants[, scan_subtype := fifelse(is.na(TF), subtype, "prespecified_TF")]
variants[, scan_id := .GRP, by = .(variant_key, region, scan_subtype, TF)]
tasks <- split(variants, by = "scan_id", keep.by = FALSE)
set.seed(461L)
task_seeds <- sample.int(.Machine$integer.max, length(tasks))
cores <- min(workers, length(tasks))
message_stage(sprintf("Scanning %d motif contexts with %d workers", length(tasks), cores))
indices <- setNames(seq_along(tasks), names(tasks))
scans <- parallel::mclapply(indices, function(i) {
  set.seed(task_seeds[i])
  value <- scan_group(tasks[[i]], pools, tested_regions)
  message_stage(sprintf("Finished motif context %d of %d", i, length(tasks)))
  value
}, mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
check_workers(scans)
status <- rbindlist(lapply(scans, `[[`, "status"), fill = TRUE)
status[, scan_subtype := fifelse(method == "p2g_scan", subtype, "prespecified_TF")]
status[, q_value := p.adjust(p_value, "BH"), by = .(method, motif_stratum)]
sites <- rbindlist(lapply(scans, `[[`, "sites"), fill = TRUE)
if (nrow(sites)) {
  sites[, c("scan_subtype", "nominated_TF") := .(fifelse(branch == "p2g", subtype, "prespecified_TF"),
                                                fifelse(branch == "p2g", NA_character_, TF))]
  sites[status, on = .(variant_key, region, scan_subtype, nominated_TF),
        c("empirical_p", "empirical_q") := .(i.p_value, i.q_value)]
  # The calibrated hypothesis is the maximum across the scanned PWM set.
  # Lower-ranked motif sites are retained with their individual match scores.
  sites[, direction_interpretation := "requires_independent_TF_and_gene_disease_evidence"]
  mechanism_path <- file.path(work, "direction_evidence.tsv")
  if (file.exists(mechanism_path)) {
    direction <- read_tsv(mechanism_path)
    require_fields(direction, c("TF", "target_gene_key", "tf_activation_sign",
                                "disease_dosage_sign", "direction_reference"), mechanism_path)
    stopifnot(!anyDuplicated(direction, by = c("TF", "target_gene_key")),
              all(direction$tf_activation_sign %in% c(-1, 1)),
              all(direction$disease_dosage_sign %in% c(-1, 1)), all(!is.na(direction$direction_reference)))
    sites[direction, on = .(TF, target_gene_key),
          c("tf_activation_sign", "disease_dosage_sign", "direction_reference") :=
            .(i.tf_activation_sign, i.disease_dosage_sign, i.direction_reference)]
    sites[!is.na(tf_activation_sign) & delta != 0, direction_interpretation :=
          fifelse(sign(delta) * tf_activation_sign == disease_dosage_sign,
                  "consistent_with_dosage_hypothesis", "opposes_dosage_hypothesis")]
  }
}
write_table(status, file.path(results, "motif_scan_status.tsv"))
if (!ncol(sites)) {
  site_columns <- c("variant_key", "TF", "pwm", "motif_start", "motif_end", "strand",
    "alt_pos", "motif_pos", "pct_ref", "pct_alt", "ref_match_p", "alt_match_p", "scan_start", "scan_end",
    "delta", "impact", "panel_maximum", "branch", "target_gene", "target_gene_key", "region",
    "subtype", "candidate_group", "common_start", "common_end", "rho_R2G", "rho_TF2G", "motif_stratum",
    "low_complexity_flag", "source_row", "p2g_source_row", "p2g_region", "eregulon", "reference_anchor",
    "coordinate_status", "ctx_region_support", "scan_subtype", "nominated_TF", "empirical_p",
    "empirical_q", "direction_interpretation")
  sites <- as.data.table(setNames(rep(list(character()), length(site_columns)), site_columns))
}
write_table(sites, file.path(results, "motif_sites.tsv.gz"))
