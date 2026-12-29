# Hearing-associated variants | Construct matched comparison sets for enrichment analyses.
local_gc <- function(ch, pos) {
  sequence <- genome38[[ch]]
  v <- Views(sequence, start = pmax(1L, pos - 100L), end = pmin(length(sequence), pos + 100L))
  abundance <- letterFrequency(v, letters = c("G", "C", "A", "T"))
  ifelse(rowSums(abundance) >= 190, rowSums(abundance[, 1:2, drop = FALSE]) / rowSums(abundance), NA_real_)
}

# Select comparison variants within the chromosome being analyzed.
match_background <- function(v, branches, reg, ch) {
  # Draw from the complete QC allele list, including variants with no peak overlap.
  v <- copy(v[strict_noncoding & !is.na(locus) & frequency_status != "unresolved",
      .(variant_key, pos, locus, tss_distance, popmax_af, popmax_an, variant_type,
        clinical_class, high_review_hearing, hearing_review_tier, candidate_group)])
  v[, case := candidate_group == "known_hearing_loss"]
  primary <- v[case | (clinical_class == "B_LB" & high_review_hearing %in% TRUE)]
  case_loci <- unique(primary[case == TRUE, locus])
  if (!length(case_loci)) return(data.table())
  v <- v[locus %chin% case_loci]
  v[, gc := local_gc(ch, pos)]
  v <- v[!is.na(gc)]
  v[, stratum := paste(locus, variant_type, cut(tss_distance, c(-1, 500, 2e3, 1e4, 5e4, Inf)),
                       cut(popmax_af, c(-1, 1e-4, .001, .01, .05, 1)),
                       cut(popmax_an, c(0, 2e3, 1e4, 5e4, Inf)),
                       cut(gc, seq(0, 1, .1), include.lowest = TRUE), sep = "|")]
  make_sets <- function(d, background) {
    if (background == "ClinVar_B_LB") d[, stratum := paste(stratum, hearing_review_tier, sep = "|")]
    d <- d[stratum %chin% d[case == TRUE, stratum]]
    d <- d[, {
      cases <- which(case)
      controls <- which(!case)
      if (!length(controls)) {
        .SD[0L]
      } else {
        n_control <- min(length(controls), 10L * length(cases))
        .SD[c(cases, controls[sample.int(length(controls), n_control)])]
      }
    }, by = stratum]
    d[, control_set := background]
    d
  }
  set.seed(3754L + match(ch, chromosomes))
  d <- rbindlist(list(make_sets(v[case | (clinical_class == "B_LB" & high_review_hearing %in% TRUE)], "ClinVar_B_LB"),
                      make_sets(v[case | clinical_class %chin% c("B_LB", "unclassified")], "GDC_sensitivity")))
  if (!nrow(d)) return(data.table())
  d[, chromosome := ch]
  d[, eligible_cases := uniqueN(v[case == TRUE, variant_key])]
  # One Boolean outcome per allele per mask, irrespective of the number of edges.
  for (branch in names(branches)) {
    b <- branches[[branch]]
    if ("joint_priority" %in% names(b)) b <- b[joint_priority == TRUE]
    d[, (branch) := as.integer(variant_key %chin% b$variant_key)]
    available <- intersect(reg$subtypes, unique(reg$atac[openness == "detected", subtype]))
    for (ct in available) {
      id <- paste(branch, ct, sep = ":")
      d[, (id) := as.integer(variant_key %chin% b[subtype == ct & openness == "detected", variant_key])]
    }
    # Equal-weight comparison to the other measured subtypes, with the same matched variants.
    if ("HC" %in% available && length(available) > 1L) {
      comparison <- paste(branch, setdiff(available, "HC"), sep = ":")
      d[, (paste(branch, "HC_minus_other_subtypes", sep = ":")) :=
          get(paste(branch, "HC", sep = ":")) - rowMeans(.SD), .SDcols = comparison]
    }
  }
  d
}

summarize_enrichment <- function(matched, results) {
  d <- rbindlist(matched, use.names = TRUE, fill = TRUE)
  if (!nrow(d)) {
    write_table(data.table(status = "no_comparable_matched_sets"), file.path(results, "enrichment.tsv"))
    return(invisible(NULL))
  }
  write_table(d, file.path(results, "enrichment_matched_alleles.tsv.gz"))
  balance <- d[, {
    weights <- .SD[, .(control_weight = sum(case) / sum(!case)), by = stratum]
    x <- merge(.SD, weights, by = "stratum")
    out <- rbindlist(lapply(c("tss_distance", "popmax_af", "popmax_an", "gc"), function(field) {
      value <- x[[field]]
      pooled <- sqrt((var(value[x$case]) + var(value[!x$case])) / 2)
      delta <- mean(value[x$case]) - weighted.mean(value[!x$case], x$control_weight[!x$case])
      data.table(covariate = field, difference = delta, standardized_difference = if (pooled > 0) delta / pooled else NA_real_)
    }))
    out
  }, by = control_set]
  write_table(balance, file.path(results, "enrichment_balance.tsv"))
  tests <- setdiff(names(d), c("stratum", "variant_key", "pos", "locus", "tss_distance", "popmax_af",
                               "popmax_an", "variant_type", "clinical_class", "high_review_hearing",
                               "hearing_review_tier",
                               "candidate_group", "case", "gc", "control_set", "chromosome", "eligible_cases"))
  set.seed(21109)
  out <- d[, rbindlist(lapply(tests, function(test) {
    x <- .SD[!is.na(get(test))]
    per_set <- x[, .(n_case = sum(case), n_control = sum(!case), numerator = sum(get(test)[case]),
                       expected = sum(get(test)[!case]) * sum(case) / sum(!case)), by = .(locus, stratum)]
    by_locus <- per_set[, .(n_case = sum(n_case), n_control = sum(n_control),
                            observed = sum(numerator), expected = sum(expected)), by = locus]
    by_locus[, excess := observed - expected]
    n <- nrow(by_locus)
    cases <- sum(by_locus$n_case)
    observed <- sum(by_locus$observed)
    expected <- sum(by_locus$expected)
    is_contrast <- endsWith(test, ":HC_minus_other_subtypes")
    effect <- sum(by_locus$excess) / cases
    fit <- data.table(mask = test, cases = cases, controls = sum(by_locus$n_control), loci = n,
                      case_minus_matched_control = effect, enrichment_ratio = if (!is_contrast && expected > 0) observed / expected else NA_real_,
                      ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, status = "insufficient_evidence")
    if (cases < 10L || n < 5L || !any(by_locus$excess != 0)) return(fit)
    permuted <- replicate(9999L, sum(by_locus$excess * sample(c(-1L, 1L), n, replace = TRUE)))
    boot <- replicate(2000L, {
      i <- sample.int(n, n, replace = TRUE)
      sum(by_locus$excess[i]) / sum(by_locus$n_case[i])
    })
    concentration <- max(abs(by_locus$excess)) / sum(abs(by_locus$excess))
    fit[, `:=`(ci_low = unname(quantile(boot, .025)), ci_high = unname(quantile(boot, .975)),
               p_value = (1 + sum(abs(permuted) >= abs(sum(by_locus$excess)) - 1e-12)) / 10000,
               status = if (concentration > .5) "single_locus_sensitive" else "tested")]
    fit
  })), by = control_set]
  out[, q_value := p.adjust(p_value, method = "BH"), by = control_set]
  write_table(out, file.path(results, "enrichment.tsv"))
}
