# Hearing-associated variants | Combine per-chromosome projections with clinical and regulatory annotations.
options(error = function() {
  traceback()
  quit(save = "no", status = 1L)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript run_revision.R PROJECT WORK [chromosome ...]")
project <- normalizePath(args[1])
work <- normalizePath(args[2])
code_root <- Sys.getenv("GWAS_CODE_ROOT")
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(code_root, "00_config.R"))
source(file.path(code_root, "01_prepare_variants.R"))
source(file.path(script_dir, "variant_evidence.R"))
source(file.path(script_dir, "regulatory_evidence.R"))
source(file.path(script_dir, "enrichment.R"))

results <- file.path(work, "results")
dir.create(results, showWarnings = FALSE)
chr_run <- if (length(args) == 2L) chromosomes else args[-(1:2)]
stopifnot(all(chr_run %chin% chromosomes), !anyDuplicated(chr_run))
refs <- file.path(work, c("gencode.gtf.gz", "clinvar_records.tsv.gz", "atac_donor.tsv.gz", "rna_donor.tsv.gz"))
missing <- refs[!file.exists(refs)]
if (length(missing)) stop("Missing inputs: ", paste(missing, collapse = ", "))

message_stage("Reading GENCODE annotation")
annotation <- import_gene_annotation(refs[1])
message_stage("Reading ClinVar evidence")
clinvar <- read_tsv(refs[2], colClasses = c(condition_id = "character"))
hearing_path <- file.path(work, "hearing_conditions.tsv")
reviewed <- if (file.exists(hearing_path)) read_tsv(hearing_path) else data.table()
splice_path <- file.path(work, "spliceai.tsv.gz")
splice <- if (file.exists(splice_path)) read_tsv(splice_path) else {
  warning("SpliceAI scores unavailable. Intragenic candidates with unresolved splicing stay outside strict groups.")
  data.table(variant_key = character(), splice_delta = numeric())
}
stopifnot(all(c("variant_key", "splice_delta") %in% names(splice)))
splice <- splice[, .(splice_delta = max_num(splice_delta)), by = variant_key]
message_stage("Loading peak, RNA and ATAC evidence")
reg <- load_regulatory_inputs(root, project, work, annotation)
variant_columns <- c("variant_key", "chr", "pos", "ref", "alt", "span_start", "span_end", "variant_type")
projection_file <- gzfile(file.path(root, "02_variant_annotation/variants_grch38.tsv.gz"), "rt")
projection_header <- strsplit(readLines(projection_file, n = 1L), "\t", fixed = TRUE)[[1L]]
close(projection_file)
projection_columns <- match(variant_columns, projection_header)
stopifnot(!anyNA(projection_columns))
process_chromosome <- function(ch) {
  message_stage(paste("Processing", ch))
  output <- file.path(results, ch)
  dir.create(output, showWarnings = FALSE)
  variant_path <- file.path(root, "tmp", paste0("variant_projection_", sub("^chr", "", ch), ".tsv.gz"))
  variants <- read_tsv(variant_path, header = FALSE, select = projection_columns)
  setnames(variants, variant_columns)
  stopifnot(!anyDuplicated(variants$variant_key), all(variants$chr == ch))
  # The compressed source table retains disease fields for the same chromosome.
  evidence <- build_variant_evidence(variants, clinvar[chr == ch], reviewed, splice,
                                     annotation, file.path(work, paste0("gdc_", ch, ".tsv.gz")), output)
  branches <- build_branches(reg, evidence, annotation, ch, output)
  matched <- match_background(evidence, branches, reg, ch)
  coverage <- rbindlist(lapply(c("ClinVar_B_LB", "GDC_sensitivity"), function(background) {
    data.table(chromosome = ch, background = background,
      strict_known = evidence[candidate_group == "known_hearing_loss", .N],
      with_comparable_af = evidence[candidate_group == "known_hearing_loss" & frequency_status != "unresolved", .N],
      matched_cases = if (nrow(matched)) matched[control_set == background & case == TRUE, .N] else 0L)
  }))
  audit <- rbindlist(lapply(names(branches), function(branch) {
    branches[[branch]][, .(chromosome = ch, branch = branch, rows = .N, variants = uniqueN(variant_key),
                           genes = uniqueN(target_gene_key), peaks = uniqueN(region))]
  }))
  message_stage(paste("Finished", ch))
  list(audit = audit, coverage = coverage, matched = matched)
}

if (length(chr_run) == 1L) {
  by_chromosome <- setNames(lapply(chr_run, process_chromosome), chr_run)
} else {
  cores <- min(workers, length(chr_run))
  message_stage(paste("Processing chromosomes using", cores, "workers"))
  by_chromosome <- parallel::mclapply(setNames(chr_run, chr_run), process_chromosome,
                                     mc.cores = cores, mc.preschedule = FALSE)
}
check_workers(by_chromosome)
write_table(rbindlist(lapply(by_chromosome, "[[", "audit")), file.path(results, "branch_counts_by_chromosome.tsv"))
write_table(rbindlist(lapply(by_chromosome, "[[", "coverage")), file.path(results, "enrichment_case_coverage.tsv"))
summarize_enrichment(lapply(by_chromosome, "[[", "matched"), results)
