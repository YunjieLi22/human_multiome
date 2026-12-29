# Hearing-associated variants | Classify candidate alleles using transcript features and disease evidence.
import_gene_annotation <- function(path) {
  records <- rtracklayer::import(path)
  fields <- as.data.table(records)
  fields[, seqnames := chrom(as.character(seqnames))]
  fields[, c("type", "transcript_type", "transcript_id") :=
    lapply(.SD, as.character), .SDcols = c("type", "transcript_type", "transcript_id")]
  fields[, stable_id := sub("\\.[0-9]+$", "", gene_id)]
  genes <- unique(fields[type == "gene", .(seqnames, start, end, strand, stable_id, gene_name, gene_type)])
  coding <- fields[type == "transcript" & transcript_type == "protein_coding", unique(transcript_id)]
  exons <- fields[type == "exon" & transcript_id %chin% coding,
                  .(seqnames, start, end, gene_name, transcript_id)]
  setorder(exons, transcript_id, start, end)
  exons[, next_start := shift(start, type = "lead"), by = transcript_id]
  introns <- exons[!is.na(next_start) & next_start > end + 1L]
  cds <- fields[type %chin% c("CDS", "start_codon", "stop_codon") & transcript_id %chin% coding,
                .(seqnames, start, end, gene_name, transcript_id, feature = "coding")]
  boundaries <- function(introns, exonic, intronic, label) rbindlist(list(
    introns[, .(seqnames, start = end - exonic + 1L, end = pmin(end + intronic, next_start - 1L),
                gene_name, transcript_id, feature = label)],
    introns[, .(seqnames, start = pmax(end + 1L, next_start - intronic), end = next_start + exonic - 1L,
                gene_name, transcript_id, feature = label)]
  ))
  features <- unique(rbindlist(list(cds, boundaries(introns, 0L, 2L, "canonical_splice"),
                                    boundaries(introns, 3L, 8L, "splice_region"))))
  list(genes = genes, features = features)
}

# Use the same reference alleles as the overlap table before joining disease records.
normalize_source <- function(x, ch) {
  if (!nrow(x)) {
    x[, variant_key := character()]
    return(x)
  }
  norm <- normalize_alleles(as.integer(x$pos), toupper(x$ref), toupper(x$alt), genome38[[ch]])
  x[, variant_key := paste_key(ch, norm$pos, norm$ref, norm$alt)]
  x[norm$status == "ok"]
}

annotate_transcripts <- function(v, annotation, ch, output) {
  features <- annotation$features[seqnames == ch]
  genes <- annotation$genes[seqnames == ch & gene_type == "protein_coding"]
  q <- gr(v$chr, v$span_start, v$span_end)
  hit <- findOverlaps(q, gr(features$seqnames, features$start, features$end), ignore.strand = TRUE)
  regions <- unique(cbind(v[queryHits(hit), .(variant_key)],
                          features[subjectHits(hit), .(gene_name, transcript_id, feature, start, end)]))
  v[, coding_or_splice := "none_detected"]
  v[variant_key %chin% regions[feature == "splice_region", variant_key], coding_or_splice := "splice_region"]
  v[variant_key %chin% regions[feature == "canonical_splice", variant_key], coding_or_splice := "canonical_splice"]
  v[variant_key %chin% regions[feature == "coding", variant_key], coding_or_splice := "coding"]
  overlaps <- findOverlaps(q, gr(genes$seqnames, genes$start, genes$end), ignore.strand = TRUE)
  v[, in_coding_gene := FALSE]
  v[unique(queryHits(overlaps)), in_coding_gene := TRUE]
  v[, `:=`(tss_distance = NA_integer_, locus = NA_character_)]
  if (nrow(genes)) {
    genes[, tss := fifelse(strand == "-", end, start)]
    setorder(genes, tss, stable_id)
    i <- findInterval(v$pos, genes$tss)
    lo <- pmax(i, 1L)
    hi <- pmin(i + 1L, nrow(genes))
    j <- ifelse(abs(v$pos - genes$tss[lo]) <= abs(v$pos - genes$tss[hi]), lo, hi)
    v[, `:=`(tss_distance = abs(pos - genes$tss[j]), locus = genes$stable_id[j])]
  }
  write_table(regions, file.path(output, "transcript_evidence.tsv.gz"))
}

build_variant_evidence <- function(v, cv, reviewed, splice, annotation, raw_path, output) {
  ch <- unique(v$chr)
  raw <- read_tsv(raw_path, colClasses = "character")
  setnames(raw, c("POS", "REF", "ALT"), c("pos", "ref", "alt"))
  raw[, raw_alt := alt]
  raw[, split_alt := FALSE]
  raw <- normalize_source(split_alt(raw), ch)
  raw <- raw[variant_key %chin% v$variant_key]
  raw_fields <- c("CDGC_diagnosis", "diagnosis", "DVD_pathogenicity", "Phenotype_dvd", "pub_dvd",
                  "Clinvar_CLNSIG", "Clinvar_CLNSIG2", "Clinvar_CLNREVSTAT", "Phenotype_clinvar",
                  "HGMD_Variantclass", "HGMD_Variantclass2", "HGMD_Phenotype")
  raw[, gdc_record := rowSums(!is.na(.SD)) > 0L, .SDcols = raw_fields]
  raw[, `:=`(af = suppressWarnings(as.numeric(gnomAD_AF_POPMAX)),
             an = suppressWarnings(as.numeric(gnomAD_AN_POPMAX)))]
  freq <- raw[!is.na(af) & af >= 0 & af <= 1,
              .(popmax_af = max(af), popmax_an = min_num(an[af == max(af)])), by = variant_key]
  v[freq, on = "variant_key", c("popmax_af", "popmax_an") := .(i.popmax_af, i.popmax_an)]
  gdc <- raw[gdc_record == TRUE, c("variant_key", "source_line", "CHROM", "pos", "ref", "raw_alt",
                                  "split_alt", raw_fields), with = FALSE]
  write_table(gdc, file.path(output, "gdc_disease_source_rows.tsv.gz"))
  v[, gdc_disease_record := variant_key %chin% gdc$variant_key]

  cv <- unique(normalize_source(cv, ch)[variant_key %chin% v$variant_key,
     .(variant_key, disease, condition_id, classification, review_status, rcv, vcv)])
  cv[, hearing_loss := grepl(paste0("^(?:(?:autosomal (?:dominant|recessive)|nonsyndromic|",
        "non-syndromic|hereditary|sensorineural|conductive|mixed|congenital) )*",
        "(?:deafness|hearing loss|hearing impairment)(?:$|[, ]+(?:autosomal|nonsyndromic|",
        "non-syndromic|[0-9]))"), disease, ignore.case = TRUE, perl = TRUE)]
  if (nrow(reviewed)) {
    stopifnot(all(c("rcv", "hearing_loss") %in% names(reviewed)), !anyDuplicated(reviewed$rcv))
    cv[reviewed, on = "rcv", hearing_loss := i.hearing_loss]
  }
  cv[, status := fcase(
    classification %chin% c("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"), "P_LP",
    classification %chin% c("Benign", "Likely benign", "Benign/Likely benign"), "B_LB",
    grepl("conflicting", classification, ignore.case = TRUE), "conflicting",
    classification == "Uncertain significance", "VUS",
    default = "other")]
  cv[, review_tier := fcase(review_status %chin% c("reviewed by expert panel", "practice guideline"), "expert",
                           review_status == "criteria provided, multiple submitters, no conflicts", "multiple_submitters",
                           default = "other")]
  write_table(cv, file.path(output, "clinvar_disease_evidence.tsv.gz"))
  summaries <- cv[, {
    hl <- .SD[hearing_loss %in% TRUE]
    positive <- "P_LP" %in% hl$status
    benign <- "B_LB" %in% hl$status
    conflict <- "conflicting" %in% hl$status || (positive && benign)
    .(hearing_disease = unique_text(hl$disease),
      hearing_status = if (nrow(hl)) "hearing_loss" else "no_verified_hearing_condition",
      clinical_class = if (conflict) "conflicting" else if (positive) "P_LP" else if (benign) "B_LB"
                       else if ("VUS" %in% hl$status) "VUS" else "unclassified",
      high_review_hearing = !conflict && any(hl$review_tier %chin% c("expert", "multiple_submitters") &
                                              hl$status %chin% c("P_LP", "B_LB")),
      hearing_review_tier = if (any(hl$review_tier == "expert" & hl$status %chin% c("P_LP", "B_LB"))) "expert"
                            else if (any(hl$review_tier == "multiple_submitters" & hl$status %chin% c("P_LP", "B_LB")))
                              "multiple_submitters" else "other",
      hearing_rcv = unique_text(hl$rcv), hearing_review = unique_text(hl$review_status))
  }, by = variant_key]
  v[summaries, on = "variant_key",
    c("hearing_disease", "hearing_status", "clinical_class", "high_review_hearing", "hearing_review_tier",
      "hearing_rcv", "hearing_review") :=
      .(i.hearing_disease, i.hearing_status, i.clinical_class, i.high_review_hearing, i.hearing_review_tier,
        i.hearing_rcv, i.hearing_review)]
  v[is.na(hearing_status), hearing_status := fifelse(gdc_disease_record, "gdc_pairing_unverified", "unknown")]
  v[is.na(clinical_class), clinical_class := "unclassified"]
  annotate_transcripts(v, annotation, ch, output)
  v[splice, on = "variant_key", splice_delta := i.splice_delta]
  v[, splice_status := fcase(
    coding_or_splice == "canonical_splice", "canonical_splice",
    coding_or_splice == "splice_region", "splice_region",
    is.finite(splice_delta) & splice_delta >= 0.2, "spliceai_flagged",
    is.finite(splice_delta) & splice_delta >= 0.1, "spliceai_uncertain",
    is.finite(splice_delta) & splice_delta >= 0, "spliceai_low",
    !in_coding_gene, "outside_protein_coding_gene",
    default = "spliceai_unavailable")]
  rna_path <- file.path(work, "rna_splice_evidence.tsv")
  if (file.exists(rna_path)) {
    rna <- read_tsv(rna_path)
    stopifnot(all(c("variant_key", "reference") %in% names(rna)), all(!is.na(rna$reference)))
    v[variant_key %chin% rna$variant_key, splice_status := "observed_aberrant_splicing"]
  }
  v[, strict_noncoding := coding_or_splice == "none_detected" &
      splice_status %chin% c("spliceai_low", "outside_protein_coding_gene")]
  v[, frequency_status := fcase(
    !is.finite(popmax_af) | !is.finite(popmax_an) | popmax_an < 1000, "unresolved",
    popmax_af < .001, "rare_lt_0.001", popmax_af < .01, "lt_0.01", default = "common")]
  v[, candidate_group := fcase(
    strict_noncoding & clinical_class == "P_LP" & high_review_hearing %in% TRUE, "known_hearing_loss",
    strict_noncoding & clinical_class %chin% c("VUS", "conflicting", "unclassified") &
      frequency_status == "rare_lt_0.001", "exploratory",
    default = "background_or_unresolved")]
  write_table(v[, .(variant_key, hearing_status, clinical_class, strict_noncoding, coding_or_splice,
                    splice_status, popmax_af, popmax_an, frequency_status, candidate_group)],
              file.path(output, "allele_classification.tsv.gz"))
  v
}
