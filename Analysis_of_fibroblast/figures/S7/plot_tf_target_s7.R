#!/usr/bin/env Rscript
# Mesenchymal analysis | Display regulatory intervals alongside TF and target expression for Figure S7.
# ==============================================================================
# Cochlear mesenchymal TF and target tracks from paired ATAC and RNA data
#
# Use the configured gene pair
# Set TF_GENE and TARGET_GENE before running the script
#   Rscript plot_tf_target_s7.R
#
# Pass a TF and target on the command line
#   Rscript plot_tf_target_s7.R ETV1 GPM6A
#   Rscript plot_tf_target_s7.R CREB5 TNC
#   Rscript plot_tf_target_s7.R KLF6 GPC3
#
# Reuse the cache in an interactive session
#   Sys.setenv(S7_NO_AUTORUN = "1")
#   source("plot_tf_target_s7.R")
#   res <- plot_tf_target_s7(tf = "ETV1", target = "GPM6A")
# ==============================================================================

# Configuration
TF_GENE     <- "ETV1"    # TF symbol, case insensitive
TARGET_GENE <- "GPM6A"   # Target symbol, case insensitive

# Optional overrides
FOCUS_SUBTYPE           <- NULL   # Use NULL for the most accessible subtype, ALL for all, or a subtype label
CUSTOM_CRE              <- NULL   # Override the inferred cCRE coordinates
CUSTOM_REGION           <- NULL   # Override the window around the TSS and cCRE
CUSTOM_MOTIF_ID         <- NULL   # Override the inferred motif ID
CANDIDATE_RANK_INDEX    <- 1L     # Select the ranked candidate
PAD_BP                  <- 10000L # Pad both ends in base pairs
GENE_BODY_SHOW_BP       <- 15000L # Minimum visible gene body length
FALLBACK_TSS_WINDOW_BP  <- 100000L # Search radius around the TSS in base pairs
ONLY_TARGET_ANNOTATION  <- TRUE   # Restrict gene annotation to the target
REBUILD_CACHE           <- FALSE  # Rebuild the cache from the three RDS files
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(Matrix)
  library(GenomicRanges)
  library(IRanges)
  library(GenomeInfoDb)
  library(TFBSTools)
  library(JASPAR2020)
  library(ggseqlogo)
  library(ggplot2)
  library(patchwork)
})

ROOT_DIR <- Sys.getenv("MESENCHYMAL_WORKDIR")
DATA_DIR <- file.path(ROOT_DIR, "data")
FRAG_DIR <- Sys.getenv("MESENCHYMAL_FRAGMENTS")
SCENIC_DIR <- file.path(ROOT_DIR, "scenic", "combined", "scenicplus_outs")
OUT_DIR  <- file.path(ROOT_DIR, "figures7gh", "new1")

FIB_LEVELS <- paste0(
  c("SERPINE2", "CA10", "NCAM2", "SPP1", "NRG1",
    "GPM6A", "THSD4", "NDST4", "GPC3"),
  "+ Fib"
)

FIB_COLORS <- setNames(
  c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
    "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"),
  FIB_LEVELS
)

# Load or build the multiome cache
load_or_build_mesenchymal_cache <- function(
  data_dir = DATA_DIR,
  frag_dir = FRAG_DIR,
  out_dir  = OUT_DIR,
  rebuild  = FALSE
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cache_file <- file.path(out_dir, "cache_mesenchymal_multiome.rds")

  if (file.exists(cache_file) && !isTRUE(rebuild)) {
    message("[1/4] Reading multiome cache ", cache_file)
    return(readRDS(cache_file))
  }

  message("[1/4] Building the cache from ", data_dir, " using the three mesenchymal RDS files")
  ages_keep <- c("pcw11", "pcw14", "pcw16")
  stages <- c(11L, 14L, 16L)

  meta_list <- vector("list", length(stages))
  rna_list  <- vector("list", length(stages))
  atac_ranges <- NULL
  motif_data  <- NULL
  motif_names <- NULL
  motif_pfm   <- NULL
  annotation  <- NULL

  for (idx in seq_along(stages)) {
    w <- stages[idx]
    rds_path <- file.path(data_dir, sprintf("mesenchymal_%d.rds", w))
    if (!file.exists(rds_path)) stop("Missing input file ", rds_path)
    message("  Reading ", basename(rds_path), " ...")
    sn <- readRDS(rds_path)

    md <- sn[[]]
    md <- md[tolower(as.character(md$age)) %in% ages_keep,
             c("age", "sample", "subtype", "nCount_ATAC"), drop = FALSE]
    cells <- rownames(md)

    rna_mat <- SeuratObject::LayerData(sn[["RNA"]], layer = "data")[, cells, drop = FALSE]
    meta_list[[idx]] <- md
    rna_list[[idx]]  <- rna_mat

    if (idx == 1L) {
      atac <- sn[["ATAC"]]
      atac_ranges <- GenomicRanges::granges(atac)
      annotation  <- Signac::Annotation(atac)
      mot_obj     <- Signac::Motifs(atac)
      if (!is.null(mot_obj)) {
        motif_data  <- mot_obj@data
        motif_names <- unlist(mot_obj@motif.names)
        motif_pfm   <- mot_obj@pwm
      }
    }
    rm(sn)
    gc(verbose = FALSE)
  }

  meta <- do.call(rbind, meta_list)
  ids  <- rownames(meta)

  # Align RNA features before combining sparse matrices
  same_rows <- all(vapply(rna_list[-1], function(x) identical(rownames(x), rownames(rna_list[[1]])), logical(1)))
  if (same_rows) {
    rna_data <- do.call(cbind, rna_list)
  } else {
    common_genes <- Reduce(intersect, lapply(rna_list, rownames))
    rna_data <- do.call(cbind, lapply(rna_list, function(x) x[common_genes, , drop = FALSE]))
  }

  stopifnot(
    !anyDuplicated(ids),
    identical(colnames(rna_data), ids),
    all(grepl("#", ids)),
    all(is.finite(meta$nCount_ATAC)),
    all(meta$nCount_ATAC >= 0)
  )

  meta$fib_s7 <- factor(meta$subtype, levels = paste0("Mesenchymal_", 0:8), labels = FIB_LEVELS)
  if (anyNA(meta$fib_s7)) stop("Unmapped mesenchymal subtype in the cell metadata")

  # Check fragment paths
  libs <- unique(sub("#.*$", "", ids))
  frag_paths <- setNames(file.path(frag_dir, paste0(libs, "_fragments.tsv.gz")), libs)
  missing_frags <- frag_paths[!file.exists(frag_paths)]
  if (length(missing_frags) > 0) {
    stop("Missing fragment files\n", paste(missing_frags, collapse = "\n"))
  }

  # Use UCSC chromosome names
  if (is.null(annotation) || length(annotation) == 0) {
    annotation <- Signac::GetGRangesFromEnsDb(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, verbose = FALSE)
  }
  if (!any(grepl("^chr", GenomeInfoDb::seqlevels(annotation)))) {
    GenomeInfoDb::seqlevelsStyle(annotation) <- "UCSC"
  }
  GenomeInfoDb::genome(annotation) <- NA_character_

  cache <- list(
    meta        = meta,
    rna_data    = rna_data,
    atac_ranges = atac_ranges,
    motif_data  = motif_data,
    motif_names = motif_names,
    motif_pfm   = motif_pfm,
    annotation  = annotation,
    frag_paths  = frag_paths
  )

  message("  Saving cache to ", cache_file)
  saveRDS(cache, cache_file)
  return(cache)
}

# Match symbols without case sensitivity
resolve_gene_symbol <- function(query, universe, label = "gene") {
  if (query %in% universe) return(query)
  hits <- universe[toupper(universe) == toupper(trimws(query))]
  if (length(hits) >= 1L) return(hits[1])
  return(NA_character_)
}

# Find a TF motif matrix
resolve_tf_motif <- function(tf_sym, cache, custom_motif_id = NULL) {
  if (!is.null(custom_motif_id) && nzchar(custom_motif_id)) {
    pfm <- TFBSTools::getMatrixByID(JASPAR2020::JASPAR2020, ID = custom_motif_id)
    return(list(id = TFBSTools::ID(pfm), name = TFBSTools::name(pfm), pfm = pfm, source = "JASPAR2020_custom"))
  }

  # Prefer exact human JASPAR2020 CORE matches
  core_hs <- TFBSTools::getMatrixSet(
    JASPAR2020::JASPAR2020,
    opts = list(collection = "CORE", species = 9606, all_versions = FALSE)
  )
  hs_names <- vapply(core_hs, TFBSTools::name, character(1))
  idx_hs <- which(toupper(hs_names) == toupper(tf_sym))
  if (length(idx_hs) > 0L) {
    pfm <- core_hs[[idx_hs[1]]]
    return(list(id = TFBSTools::ID(pfm), name = TFBSTools::name(pfm), pfm = pfm, source = "JASPAR2020_human_CORE"))
  }

  # Try vertebrate CORE entries and complex members
  core_vt <- TFBSTools::getMatrixSet(
    JASPAR2020::JASPAR2020,
    opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE)
  )
  vt_names <- vapply(core_vt, TFBSTools::name, character(1))
  idx_vt <- which(toupper(vt_names) == toupper(tf_sym))
  if (length(idx_vt) == 0L) {
    idx_vt <- which(vapply(strsplit(toupper(vt_names), "::"), function(parts) toupper(tf_sym) %in% parts, logical(1)))
  }
  if (length(idx_vt) > 0L) {
    pfm <- core_vt[[idx_vt[1]]]
    return(list(id = TFBSTools::ID(pfm), name = TFBSTools::name(pfm), pfm = pfm, source = "JASPAR2020_vertebrates_CORE"))
  }

  # Fall back to motifs stored in the ATAC object
  if (!is.null(cache$motif_names) && !is.null(cache$motif_pfm)) {
    idx_at <- which(toupper(cache$motif_names) == toupper(tf_sym))
    if (length(idx_at) > 0L) {
      mid <- names(cache$motif_names)[idx_at[1]]
      return(list(id = mid, name = unname(cache$motif_names[idx_at[1]]), pfm = cache$motif_pfm[[mid]], source = "ATAC_object_Motifs"))
    }
  }

  return(NULL)
}

# Format matrices for ggseqlogo
pfm_to_logo_matrix <- function(pfm_obj, tf_sym = "") {
  if (inherits(pfm_obj, "PFMatrix")) {
    if (toupper(tf_sym) == "CREB5") {
      pfm_obj <- TFBSTools::reverseComplement(pfm_obj)
    }
    return(as(pfm_obj, "matrix"))
  }
  mat <- as.matrix(pfm_obj)
  if (any(mat < 0, na.rm = TRUE)) {
    # Convert log odds to probabilities
    mat <- 2^mat
    mat <- sweep(mat, 2, colSums(mat), "/")
  }
  return(mat)
}

# Find the target chromosome and strand-aware TSS
get_target_gene_info <- function(target_sym, cache, scenic_dir = SCENIC_DIR) {
  anno <- cache$annotation
  g_sub <- anno[!is.na(anno$gene_name) & toupper(anno$gene_name) == toupper(target_sym)]
  if (length(g_sub) == 0L && requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)) {
    ens_anno <- Signac::GetGRangesFromEnsDb(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, verbose = FALSE)
    GenomeInfoDb::seqlevelsStyle(ens_anno) <- "UCSC"
    GenomeInfoDb::genome(ens_anno) <- NA_character_
    g_sub <- ens_anno[!is.na(ens_anno$gene_name) & toupper(ens_anno$gene_name) == toupper(target_sym)]
  }
  if (length(g_sub) == 0L) {
    stop("Target missing from the genome annotation - ", target_sym)
  }

  # Prefer primary chromosomes
  chr_counts <- sort(table(as.character(GenomicRanges::seqnames(g_sub))), decreasing = TRUE)
  std_chrs <- intersect(names(chr_counts), paste0("chr", c(1:22, "X", "Y")))
  main_chr <- if (length(std_chrs) > 0L) std_chrs[1] else names(chr_counts)[1]
  g_sub <- g_sub[as.character(GenomicRanges::seqnames(g_sub)) == main_chr]

  strd <- as.character(GenomicRanges::strand(g_sub)[1])
  gene_min <- min(GenomicRanges::start(g_sub))
  gene_max <- max(GenomicRanges::end(g_sub))
  tss_anno <- if (strd == "-") gene_max else gene_min

  # Include TSS candidates from SCENIC+ annotation
  tss_candidates <- tss_anno
  sc_ann_path <- file.path(scenic_dir, "genome_annotation.tsv")
  if (file.exists(sc_ann_path)) {
    sc_ann <- read.delim(sc_ann_path, stringsAsFactors = FALSE)
    sc_tss <- sc_ann$Transcription_Start_Site[
      toupper(sc_ann$Gene) == toupper(target_sym) & sc_ann$Chromosome == main_chr
    ]
    sc_tss <- sc_tss[is.finite(sc_tss)]
    if (length(sc_tss) > 0L) tss_candidates <- unique(c(sc_tss, tss_anno))
  }

  list(
    symbol         = unique(g_sub$gene_name)[1],
    chr            = main_chr,
    strand         = strd,
    gene_min       = gene_min,
    gene_max       = gene_max,
    tss_primary    = tss_anno,
    tss_candidates = tss_candidates,
    gene_gr        = g_sub
  )
}

# Resolve regulatory elements for the gene pair
resolve_tf_target_cre <- function(
  tf_sym,
  target_info,
  motif_info,
  cache,
  frags,
  scenic_dir          = SCENIC_DIR,
  custom_cre          = NULL,
  rank_index          = 1L,
  fallback_window_bp  = 100000L
) {
  target_sym <- target_info$symbol
  main_chr   <- target_info$chr

  # Use explicit CRE coordinates when supplied
  if (!is.null(custom_cre) && nzchar(custom_cre)) {
    loc <- strsplit(trimws(custom_cre), "[:-]")[[1]]
    cre <- c(as.integer(loc[2]), as.integer(loc[3]))
    cand_df <- data.frame(
      source = "manual_CUSTOM_CRE",
      Region_1based = sprintf("%s-%d-%d", loc[1], cre[1], cre[2]),
      TF = tf_sym,
      Gene = target_sym,
      stringsAsFactors = FALSE
    )
    return(list(chr = loc[1], cre = cre, source = "manual_CUSTOM_CRE", candidates = cand_df))
  }

  # Search direct eRegulons first
  direct_file <- file.path(scenic_dir, "eRegulon_direct.tsv")
  if (file.exists(direct_file)) {
    reg_dir <- read.delim(direct_file, stringsAsFactors = FALSE)
    hits <- reg_dir[
      toupper(reg_dir$TF) == toupper(tf_sym) &
        toupper(reg_dir$Gene) == toupper(target_sym) &
        is.finite(reg_dir$triplet_rank),
      , drop = FALSE
    ]
    if (nrow(hits) > 0L) {
      hits <- hits[order(hits$triplet_rank, hits$Region), , drop = FALSE]
      pick <- min(max(1L, as.integer(rank_index)), nrow(hits))
      loc  <- strsplit(hits$Region[pick], "[:-]")[[1]]
      # Convert BED starts to one-based coordinates
      cre  <- c(as.integer(loc[2]) + 1L, as.integer(loc[3]))
      hits$Region_1based <- vapply(strsplit(hits$Region, "[:-]"), function(x) {
        sprintf("%s-%d-%d", x[1], as.integer(x[2]) + 1L, as.integer(x[3]))
      }, character(1))
      hits$source <- "SCENIC+_eRegulon_direct"
      return(list(chr = loc[1], cre = cre, source = "SCENIC+_eRegulon_direct", candidates = hits))
    }
  }

  # Search extended eRegulons
  ext_file <- file.path(scenic_dir, "eRegulons_extended.tsv")
  if (file.exists(ext_file)) {
    reg_ext <- read.delim(ext_file, stringsAsFactors = FALSE)
    hits <- reg_ext[
      toupper(reg_ext$TF) == toupper(tf_sym) &
        toupper(reg_ext$Gene) == toupper(target_sym) &
        is.finite(reg_ext$triplet_rank),
      , drop = FALSE
    ]
    if (nrow(hits) > 0L) {
      hits <- hits[order(hits$triplet_rank, hits$Region), , drop = FALSE]
      pick <- min(max(1L, as.integer(rank_index)), nrow(hits))
      loc  <- strsplit(hits$Region[pick], "[:-]")[[1]]
      cre  <- c(as.integer(loc[2]) + 1L, as.integer(loc[3]))
      hits$Region_1based <- vapply(strsplit(hits$Region, "[:-]"), function(x) {
        sprintf("%s-%d-%d", x[1], as.integer(x[2]) + 1L, as.integer(x[3]))
      }, character(1))
      hits$source <- "SCENIC+_eRegulons_extended"
      return(list(chr = loc[1], cre = cre, source = "SCENIC+_eRegulons_extended", candidates = hits))
    }
  }

  # Search nearby ATAC peaks for the TF motif
  message("  No direct SCENIC+ link for ", tf_sym, " -> ", target_sym,
          ". Searching nearby ATAC peaks for motif matches (+/-", fallback_window_bp, " bp)...")
  if (is.null(cache$atac_ranges) || is.null(cache$motif_data)) {
    stop("No SCENIC+ link or cached ATAC motif matrix available.")
  }

  # Identify the TF motif column
  m_idx <- which(toupper(cache$motif_names) == toupper(tf_sym))
  if (length(m_idx) == 0L && !is.null(motif_info) && motif_info$id %in% colnames(cache$motif_data)) {
    m_col <- motif_info$id
  } else if (length(m_idx) > 0L) {
    m_col <- names(cache$motif_names)[m_idx[1]]
  } else {
    stop("No ATAC motif for ", tf_sym, ". Check TF_GENE.")
  }

  # Select peaks near the target TSS
  win_search <- GenomicRanges::GRanges(
    main_chr,
    IRanges::IRanges(
      max(1L, as.integer(target_info$tss_primary - fallback_window_bp)),
      as.integer(target_info$tss_primary + fallback_window_bp)
    )
  )

  cand_gr <- IRanges::subsetByOverlaps(cache$atac_ranges, win_search, ignore.strand = TRUE)
  if (length(cand_gr) == 0L) {
    stop(target_sym, " has no ATAC peaks within ", fallback_window_bp, " bp of the TSS.")
  }
  cand_ids <- Signac::GRangesToString(cand_gr)
  cand_ids <- intersect(cand_ids, rownames(cache$motif_data))
  motif_hits <- cand_ids[cache$motif_data[cand_ids, m_col] > 0]

  if (length(motif_hits) == 0L) {
    stop(target_sym, " has no peaks within ", fallback_window_bp, " bp of the TSS containing the ", tf_sym,
         " Motif (", m_col, ") motif. Try increasing FALLBACK_TSS_WINDOW_BP.")
  }

  hit_gr <- Signac::StringToGRanges(motif_hits)
  ids <- rownames(cache$meta)
  fmat <- Signac::FeatureMatrix(fragments = frags, features = hit_gr, cells = ids, verbose = FALSE)
  tot_counts <- Matrix::rowSums(fmat)
  dist_to_tss <- abs(0.5 * (GenomicRanges::start(hit_gr) + GenomicRanges::end(hit_gr)) - target_info$tss_primary)
  names(dist_to_tss) <- motif_hits

  cand_df <- data.frame(
    source        = "ATAC_Motif_TSS_window",
    Region_1based = motif_hits,
    TF            = tf_sym,
    Gene          = target_sym,
    motif_id      = m_col,
    total_counts  = as.numeric(tot_counts[motif_hits]),
    dist_to_tss   = as.numeric(dist_to_tss[motif_hits]),
    stringsAsFactors = FALSE
  )
  cand_df$total_counts[is.na(cand_df$total_counts)] <- 0
  cand_df <- cand_df[order(-cand_df$total_counts, cand_df$dist_to_tss), , drop = FALSE]

  pick <- min(max(1L, as.integer(rank_index)), nrow(cand_df))
  chosen <- Signac::StringToGRanges(cand_df$Region_1based[pick])
  cre <- c(as.integer(GenomicRanges::start(chosen)), as.integer(GenomicRanges::end(chosen)))
  list(chr = main_chr, cre = cre, source = "ATAC_Motif_TSS_window", candidates = cand_df)
}

# Plot the selected gene pair
plot_tf_target_s7 <- function(
  tf                     = TF_GENE,
  target                 = TARGET_GENE,
  out_dir                = OUT_DIR,
  focus_subtype          = FOCUS_SUBTYPE,
  custom_cre             = CUSTOM_CRE,
  custom_region          = CUSTOM_REGION,
  custom_motif_id        = CUSTOM_MOTIF_ID,
  candidate_rank_index   = CANDIDATE_RANK_INDEX,
  pad_bp                 = PAD_BP,
  gene_body_show_bp      = GENE_BODY_SHOW_BP,
  fallback_tss_window_bp = FALLBACK_TSS_WINDOW_BP,
  only_target_annotation = ONLY_TARGET_ANNOTATION,
  rebuild_cache          = REBUILD_CACHE,
  cache                  = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(cache)) {
    cache <- load_or_build_mesenchymal_cache(out_dir = out_dir, rebuild = rebuild_cache)
  }

  rna_genes  <- rownames(cache$rna_data)
  anno_genes <- unique(na.omit(cache$annotation$gene_name))
  all_genes  <- unique(c(rna_genes, anno_genes))

  tf_sym     <- resolve_gene_symbol(tf, rna_genes, "TF")
  target_sym <- resolve_gene_symbol(target, all_genes, "target gene")

  if (is.na(tf_sym)) {
    stop("TF '", tf, "' is missing from RNA. Check the symbol.")
  }
  if (is.na(target_sym)) {
    stop("Target '", target, "' is missing from the annotation. Check the symbol.")
  }

  # Check for reversed TF and target arguments
  motif_info <- resolve_tf_motif(tf_sym, cache, custom_motif_id = custom_motif_id)
  if (is.null(motif_info)) {
    rev_motif <- resolve_tf_motif(target_sym, cache, custom_motif_id = NULL)
    if (!is.null(rev_motif)) {
      stop(
        "No motif for '", tf_sym, "' but '", target_sym,
        "' has a known motif (", rev_motif$id, ").\n",
        "  Check argument order. Try TF_GENE <- \"", target_sym,
        "\"; TARGET_GENE <- \"", tf_sym, "\""
      )
    }
    warning("No JASPAR2020 or ATAC motif for ", tf_sym, ". Only coverage and expression will be plotted.")
  } else {
    message(sprintf("[2/4] Matched %s motif %s (%s, source %s)",
                    tf_sym, motif_info$id, motif_info$name, motif_info$source))
  }

  # Attach fragments from 15 libraries
  ids <- rownames(cache$meta)
  ids_by_lib <- split(ids, sub("#.*$", "", ids))
  frags <- lapply(names(ids_by_lib), function(lib) {
    lib_ids <- ids_by_lib[[lib]]
    Signac::CreateFragmentObject(
      path = unname(cache$frag_paths[[lib]]),
      cells = setNames(sub("^[^#]+#", "", lib_ids), lib_ids),
      validate.fragments = FALSE,
      verbose = FALSE
    )
  })

  # Locate the target gene and cCRE
  target_info <- get_target_gene_info(target_sym, cache)
  cre_res <- resolve_tf_target_cre(
    tf_sym             = tf_sym,
    target_info        = target_info,
    motif_info         = motif_info,
    cache              = cache,
    frags              = frags,
    custom_cre         = custom_cre,
    rank_index         = candidate_rank_index,
    fallback_window_bp = fallback_tss_window_bp
  )

  chr <- cre_res$chr
  cre <- cre_res$cre
  cre_gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(cre[1], cre[2]))

  prefix <- file.path(out_dir, sprintf("FigS7_%s_%s", tf_sym, target_info$symbol))
  write.csv(cre_res$candidates, paste0(prefix, "_candidates.csv"), row.names = FALSE)

  # Include both the TSS and cCRE in the window
  if (!is.null(custom_region) && nzchar(custom_region)) {
    region <- gsub(":", "-", trimws(custom_region))
  } else {
    nearest_tss <- target_info$tss_candidates[which.min(abs(target_info$tss_candidates - mean(cre)))]
    if (target_info$strand == "-") {
      gene_anchor_left  <- max(target_info$gene_min, target_info$tss_primary - as.integer(gene_body_show_bp))
      gene_anchor_right <- target_info$tss_primary
    } else {
      gene_anchor_left  <- target_info$tss_primary
      gene_anchor_right <- min(target_info$gene_max, target_info$tss_primary + as.integer(gene_body_show_bp))
    }
    win_left  <- max(1L, as.integer(min(nearest_tss - pad_bp, gene_anchor_left, cre[1] - pad_bp)))
    win_right <- as.integer(max(nearest_tss + pad_bp, gene_anchor_right, cre[2] + pad_bp))
    region    <- sprintf("%s-%d-%d", chr, win_left, win_right)
  }

  message(sprintf("[3/4] Source %s | cCRE (1-based) %s:%d-%d | Window %s",
                  cre_res$source, chr, cre[1], cre[2], region))

  # Calculate fragment counts and normalized accessibility for nine subtypes
  raw_fmat <- Signac::FeatureMatrix(fragments = frags, features = cre_gr, cells = ids, verbose = FALSE)
  feat_id  <- Signac::GRangesToString(cre_gr)
  atac_counts <- Matrix::Matrix(0, nrow = 1L, ncol = length(ids),
                                dimnames = list(feat_id, ids), sparse = TRUE)
  common_c <- intersect(ids, colnames(raw_fmat))
  if (nrow(raw_fmat) >= 1L && length(common_c) > 0L) {
    atac_counts[1L, common_c] <- raw_fmat[1L, common_c]
  }

  tf_vec <- as.numeric(cache$rna_data[tf_sym, ids])
  tg_vec <- if (target_info$symbol %in% rownames(cache$rna_data)) {
    as.numeric(cache$rna_data[target_info$symbol, ids])
  } else {
    rep(NA_real_, length(ids))
  }

  by_group <- split(seq_along(ids), cache$meta$fib_s7, drop = TRUE)
  score_df <- do.call(rbind, lapply(names(by_group), function(g) {
    i <- by_group[[g]]
    depth <- sum(cache$meta$nCount_ATAC[i])
    cnt   <- sum(atac_counts[1L, i])
    data.frame(
      group            = g,
      cells            = length(i),
      CRE_counts       = cnt,
      ATAC_depth       = depth,
      CRE_score_per10k = if (depth > 0) 1e4 * cnt / depth else 0,
      TF_mean_expr     = mean(tf_vec[i]),
      TF_pct_expr      = 100 * mean(tf_vec[i] > 0),
      Target_mean_expr = mean(tg_vec[i]),
      region_1based    = sprintf("%s-%d-%d", chr, cre[1], cre[2]),
      cre_source       = cre_res$source,
      stringsAsFactors = FALSE
    )
  }))
  score_df <- score_df[order(-score_df$CRE_score_per10k), , drop = FALSE]

  if (is.null(focus_subtype) || !nzchar(focus_subtype)) {
    score_df$highlight <- score_df$CRE_score_per10k == max(score_df$CRE_score_per10k) & score_df$CRE_counts > 0
  } else if (toupper(focus_subtype) == "ALL") {
    score_df$highlight <- rep(TRUE, nrow(score_df))
  } else {
    if (!focus_subtype %in% FIB_LEVELS) {
      stop("FOCUS_SUBTYPE '", focus_subtype, "' must be one of ", paste(FIB_LEVELS, collapse = ", "))
    }
    score_df$highlight <- score_df$group == focus_subtype
  }

  focus_groups <- score_df$group[score_df$highlight]
  if (length(focus_groups) == 0L) {
    stop("No fragments in this cCRE. Check coordinates and fragment files.")
  }
  write.csv(score_df, paste0(prefix, "_subtype_scores.csv"), row.names = FALSE)
  message("  Highlighted subtypes - ", paste(focus_groups, collapse = ", "))

  # Keep at least two features for Signac
  rna_keep <- unique(intersect(c(tf_sym, target_info$symbol), rownames(cache$rna_data)))
  if (length(rna_keep) < 2L) {
    rna_keep <- unique(c(rna_keep, head(rownames(cache$rna_data), 2L)))
  }
  rna_sub   <- cache$rna_data[rna_keep, ids, drop = FALSE]
  rna_assay <- SeuratObject::CreateAssay5Object(counts = rna_sub, data = rna_sub)
  sn_plot   <- Seurat::CreateSeuratObject(counts = rna_assay, assay = "RNA", meta.data = cache$meta)

  anno_use <- if (isTRUE(only_target_annotation)) {
    target_info$gene_gr
  } else {
    cache$annotation
  }

  dummy_gr     <- GenomicRanges::shift(cre_gr, shift = 1000L)
  assay_ranges <- c(cre_gr, dummy_gr)
  dummy_mat    <- Matrix::Matrix(0, nrow = 1L, ncol = length(ids),
                                 dimnames = list(Signac::GRangesToString(dummy_gr), ids), sparse = TRUE)
  atac_assay_counts <- rbind(atac_counts, dummy_mat)

  sn_plot[["ATAC"]] <- Signac::CreateChromatinAssay(
    counts       = atac_assay_counts,
    ranges       = assay_ranges,
    fragments    = frags,
    annotation   = anno_use,
    min.cells    = 0,
    min.features = 0
  )
  sn_plot$nCount_ATAC <- cache$meta[colnames(sn_plot), "nCount_ATAC"]
  Seurat::DefaultAssay(sn_plot) <- "ATAC"

  # Plot ATAC coverage and highlight the candidate enhancer
  message("[4/4] Rendering multiome tracks")
  p_cov <- Signac::CoveragePlot(
    object     = sn_plot,
    region     = region,
    assay      = "ATAC",
    group.by   = "fib_s7",
    annotation = FALSE,
    peaks      = FALSE,
    links      = FALSE
  )[[1]]

  band_df <- data.frame(
    group = factor(focus_groups, levels = FIB_LEVELS),
    left  = cre[1],
    right = cre[2]
  )

  p_cov <- p_cov +
    ggplot2::geom_rect(
      data        = band_df,
      mapping     = ggplot2::aes(xmin = left, xmax = right),
      ymin        = 0,
      ymax        = Inf,
      inherit.aes = FALSE,
      fill        = "#E661A5",
      alpha       = 0.28
    ) +
    ggplot2::scale_fill_manual(values = FIB_COLORS) +
    ggplot2::labs(title = sub("-", ":", region), y = NULL)

  # Show gene structure and transcription direction
  p_gene <- Signac::AnnotationPlot(sn_plot[["ATAC"]], region = region)

  # Plot single-cell TF expression
  p_expr <- Signac::ExpressionPlot(
    object   = sn_plot,
    features = tf_sym,
    assay    = "RNA",
    group.by = "fib_s7",
    slot     = "data"
  ) &
    ggplot2::scale_fill_manual(values = FIB_COLORS) &
    ggplot2::labs(x = tf_sym) &
    ggplot2::theme(axis.title.x = ggplot2::element_text())

  p_tracks <- Signac::CombineTracks(
    plotlist        = list(p_cov, p_gene),
    expression.plot = p_expr,
    heights         = c(10, 2),
    widths          = c(5, 1)
  )

  # Draw the TF motif in bits
  if (!is.null(motif_info)) {
    logo_mat <- pfm_to_logo_matrix(motif_info$pfm, tf_sym = tf_sym)
    p_logo <- ggseqlogo::ggseqlogo(logo_mat, method = "bits", seq_type = "dna") +
      ggplot2::scale_y_continuous(limits = c(0, 2), breaks = seq(0, 2, by = 0.5), expand = c(0, 0)) +
      ggplot2::labs(y = paste(tf_sym, "motif (bits)"), x = NULL) +
      ggplot2::theme_classic(base_size = 11) +
      ggplot2::theme(
        axis.line.x  = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
      )
    p_final <- patchwork::wrap_plots(p_tracks, p_logo, ncol = 1, heights = c(5, 1))
  } else {
    p_final <- p_tracks
  }

  pdf_file <- paste0(prefix, ".pdf")
  png_file <- paste0(prefix, ".png")
  ggplot2::ggsave(pdf_file, p_final, width = 9, height = 6)
  ggplot2::ggsave(png_file, p_final, width = 9, height = 6, dpi = 300)

  message("======================================================================")
  message("Plots complete")
  message("  Vector PDF ", pdf_file)
  message("  PNG preview ", png_file)
  message("  Candidate sites ", paste0(prefix, "_candidates.csv"))
  message("  Subtype scores ", paste0(prefix, "_subtype_scores.csv"))
  message("======================================================================")

  invisible(list(
    plot       = p_final,
    pdf        = pdf_file,
    png        = png_file,
    region     = region,
    cre        = cre,
    focus      = focus_groups,
    motif      = motif_info,
    scores     = score_df,
    candidates = cre_res$candidates
  ))
}

# Run with Rscript plot_tf_target_s7.R TF TARGET
if (sys.nframe() == 0L && Sys.getenv("S7_NO_AUTORUN") != "1") {
  cli_args <- commandArgs(trailingOnly = TRUE)
  if (length(cli_args) >= 2L) {
    TF_GENE     <- cli_args[1]
    TARGET_GENE <- cli_args[2]
  } else if (length(cli_args) == 1L) {
    stop("Supply both genes, e.g. Rscript plot_tf_target_s7.R ETV1 GPM6A")
  }
  plot_tf_target_s7(tf = TF_GENE, target = TARGET_GENE)
}
