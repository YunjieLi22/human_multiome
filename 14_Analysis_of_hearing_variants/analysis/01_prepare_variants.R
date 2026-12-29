# Hearing-associated variants | Normalize alleles and reconcile external DVPred records with GRCh38 keys.

split_alt <- function(x) {
  multi <- which(!is.na(x$alt) & grepl(",", x$alt, fixed = TRUE))
  if (!length(multi)) return(x)
  alts <- strsplit(x$alt[multi], ",", fixed = TRUE)
  expanded <- x[rep(multi, lengths(alts))]
  expanded[, alt := unlist(alts, use.names = FALSE)]
  expanded[, split_alt := TRUE]
  rbindlist(list(x[-multi], expanded), use.names = TRUE)
}

normalize_alleles <- function(pos, ref, alt, sequence) {
  n <- length(pos)
  status <- rep("ok", n)
  valid_pos <- !is.na(pos) & pos >= 1L & pos <= length(sequence)
  literal <- !is.na(ref) & !is.na(alt) & grepl("^[ACGT]+$", ref) & grepl("^[ACGT]+$", alt)
  status[!valid_pos] <- "invalid_position"
  status[valid_pos & !literal] <- "unsupported_allele"
  valid <- which(valid_pos & literal)
  ref_width <- nchar(ref)
  alt_width <- nchar(alt)
  out_of_range <- valid[pos[valid] + ref_width[valid] - 1 > length(sequence)]
  status[out_of_range] <- "ref_end_out_of_range"
  valid <- setdiff(valid, out_of_range)
  if (length(valid)) {
    ref_match <- as.character(Views(sequence, start = pos[valid], width = ref_width[valid])) == ref[valid]
    status[valid[!ref_match]] <- "reference_mismatch"
    status[valid[ref_match & ref[valid] == alt[valid]]] <- "no_allele_change"
  }
  valid <- which(status == "ok")
  changed <- valid[ref_width[valid] > 1L | alt_width[valid] > 1L]
  if (length(changed)) {
    a <- ref[changed]
    b <- alt[changed]
    at <- pos[changed]
    # Trim identical suffixes and rotate through repeated bases for a leftmost representation.
    repeat {
      ar <- nchar(a)
      br <- nchar(b)
      same <- substr(a, ar, ar) == substr(b, br, br)
      trim <- which(same & pmin(ar, br) > 1L)
      shift <- which(same & pmin(ar, br) == 1L & ar != br & at > 1L)
      if (!length(trim) && !length(shift)) break
      if (length(trim)) {
        a[trim] <- substr(a[trim], 1L, ar[trim] - 1L)
        b[trim] <- substr(b[trim], 1L, br[trim] - 1L)
      }
      if (length(shift)) {
        prev <- as.character(Views(sequence, start = at[shift] - 1L, width = 1L))
        usable <- grepl("^[ACGT]$", prev)
        if (!all(usable)) {
          # At a reference gap, do not rotate across the unresolved base.
          status[changed[shift[!usable]]] <- "normalization_reference_gap"
          a[shift[!usable]] <- paste0(a[shift[!usable]], "!")
          shift <- shift[usable]
          prev <- prev[usable]
        }
        if (length(shift)) {
          a[shift] <- paste0(prev, substr(a[shift], 1L, ar[shift] - 1L))
          b[shift] <- paste0(prev, substr(b[shift], 1L, br[shift] - 1L))
          at[shift] <- at[shift] - 1L
        }
      }
    }
    repeat {
      prefix <- which(nchar(a) > 1L & nchar(b) > 1L & substr(a, 1L, 1L) == substr(b, 1L, 1L))
      if (!length(prefix)) break
      a[prefix] <- substring(a[prefix], 2L)
      b[prefix] <- substring(b[prefix], 2L)
      at[prefix] <- at[prefix] + 1L
    }
    ref[changed] <- a
    alt[changed] <- b
    pos[changed] <- at
  }
  nr <- nchar(ref)
  na <- nchar(alt)
  first_same <- substr(ref, 1L, 1L) == substr(alt, 1L, 1L)
  last_same <- substr(ref, nr, nr) == substr(alt, na, na)
  insertion <- which(status == "ok" & nr == 1L & na > 1L & (first_same | last_same))
  deletion <- which(status == "ok" & na == 1L & nr > 1L & (first_same | last_same))
  start <- pos
  end <- pos + nr - 1L
  start[deletion] <- pos[deletion] + as.integer(first_same[deletion])
  end[deletion] <- end[deletion] - as.integer(!first_same[deletion] & last_same[deletion])
  start[insertion] <- pmax(1L, pos[insertion] - as.integer(!first_same[insertion]))
  end[insertion] <- start[insertion]
  type <- rep("complex", n)
  type[which(nr == 1L & na == 1L)] <- "SNV"
  type[which(nr == na & nr > 1L)] <- "MNV"
  type[insertion] <- "insertion"
  type[deletion] <- "deletion"
  data.table(pos, ref, alt, span_start = start, span_end = end, variant_type = type, status)
}

read_dvpred <- function() {
  dv <- fread(cmd = paste("cut -f1-10 --",shQuote(file.path(data_dir,"dvpred.tsv"))),
              sep="\t", quote="", na.strings=c("",".","NA"),fill=TRUE,nThread=1L)
  require_fields(dv, c("chrom", "pos", "ref", "alt", "gbdt", "symbol", "hgvsc", "hgvsp", "consequence"), "DVPred")
  dv <- dv[, .(chr = chrom(chrom), pos = suppressWarnings(as.integer(pos)), ref = toupper(ref),
               alt = toupper(alt), score = suppressWarnings(as.numeric(gbdt)),
               symbol, hgvsc, hgvsp, consequence)]
  dv[!is.finite(score) | score < 0 | score > 1, score := NA_real_]
  dv[, split_alt := FALSE]
  dv <- split_alt(dv)
  dv[, key19 := paste_key(chr, pos, ref, alt)]
  keys <- c("key19","chr","pos","ref","alt")
  is_duplicate <- duplicated(dv$key19) | duplicated(dv$key19,fromLast=TRUE)
  singles <- dv[!is_duplicate,.(key19,chr,pos,ref,alt,dvpred_n_rows=1L,
      dvpred_distinct_scores=as.integer(!is.na(score)),score_candidate=score,dvpred_score_min=score,
      dvpred_score_max=score,dvpred_genes=symbol,dvpred_hgvsc=hgvsc,dvpred_hgvsp=hgvsp,dvpred_consequence=consequence)]
  multiples <- dv[is_duplicate, .(dvpred_n_rows=.N,dvpred_distinct_scores=uniqueN(score,na.rm=TRUE),
      score_candidate=min_num(score),dvpred_score_min=min_num(score),dvpred_score_max=max_num(score),
      dvpred_genes=unique_text(symbol),dvpred_hgvsc=unique_text(hgvsc),dvpred_hgvsp=unique_text(hgvsp),
      dvpred_consequence=unique_text(consequence)),by=keys]
  aggreg <- rbindlist(list(singles,multiples),use.names=TRUE)
  message_stage(sprintf("Loaded %s distinct DVPred hg19 alleles",nrow(aggreg)))
  aggreg[, dvpred_score := fifelse(dvpred_distinct_scores == 1L, score_candidate, NA_real_)]
  aggreg[, score_candidate := NULL]
  chain <- rtracklayer::import.chain(chain_file)
  valid <- which(aggreg$chr %chin% chromosomes & is.finite(aggreg$pos) & aggreg$pos > 0L &
                   grepl("^[ACGT]+$", aggreg$ref) & grepl("^[ACGT]+$", aggreg$alt))
  aggreg[, map_status := "invalid_hg19_record"]
  aggreg[valid, map_status := "unmapped_or_nonunique"]
  raw <- aggreg[valid]
  lifted <- rtracklayer::liftOver(gr(raw$chr, raw$pos, raw$pos + nchar(raw$ref) - 1L, "+"), chain)
  single <- which(lengths(lifted) == 1L)
  result <- unlist(lifted[single], use.names = FALSE)
  eligible <- which(width(result) == nchar(raw$ref[single]) & as.character(seqnames(result)) %chin% chromosomes)
  m <- aggreg[valid[single[eligible]]]
  mapped <- result[eligible]
  m[, orientation := as.character(strand(mapped))]
  m[, chr38 := as.character(seqnames(mapped))]
  m[, pos38 := start(mapped)]
  m[, ref38 := ref]
  m[, alt38 := alt]
  reverse <- which(m$orientation == "-")
  m[reverse, ref38 := as.character(reverseComplement(DNAStringSet(ref38)))]
  m[reverse, alt38 := as.character(reverseComplement(DNAStringSet(alt38)))]
  by_chrom <- split(m, by = "chr38", keep.by = TRUE)
  mapped_normalized <- parallel::mclapply(by_chrom, function(k) {
    norm <- normalize_alleles(k$pos38, k$ref38, k$alt38, genome38[[k$chr38[1L]]])
    k[, map_status := norm$status]
    k[, variant_key := ifelse(map_status == "ok", paste_key(chr38, norm$pos, norm$ref, norm$alt), NA_character_)]
    k[, .(key19, map_status, variant_key, orientation)]
  }, mc.cores = workers)
  check_workers(mapped_normalized)
  m <- rbindlist(mapped_normalized)
  aggreg[m, on = "key19", c("map_status","variant_key","orientation") :=
          .(i.map_status, i.variant_key, i.orientation)]
  aggreg
}

collapse_dvpred_mappings <- function(dv) {
  x <- dv[map_status=="ok", .(variant_key,dvpred_hg19_keys=key19,dvpred_n_rows,
    dvpred_min=dvpred_score_min,dvpred_max=dvpred_score_max,dvpred_genes,dvpred_hgvsc,dvpred_hgvsp,
    dvpred_consequence,dvpred_chain_strand=orientation)]
  repeated <- duplicated(x$variant_key)|duplicated(x$variant_key,fromLast=TRUE)
  multiple <- x[repeated,.(dvpred_hg19_keys=unique_text(dvpred_hg19_keys),
    dvpred_n_rows=sum(dvpred_n_rows),dvpred_min=min_num(dvpred_min),dvpred_max=max_num(dvpred_max),
    dvpred_genes=unique_text(dvpred_genes),dvpred_hgvsc=unique_text(dvpred_hgvsc),
    dvpred_hgvsp=unique_text(dvpred_hgvsp),dvpred_consequence=unique_text(dvpred_consequence),
    dvpred_chain_strand=unique_text(dvpred_chain_strand)),by=variant_key]
  out <- rbindlist(list(x[!repeated],multiple),use.names=TRUE)
  out[,dvpred_external_score:=fifelse(is.finite(dvpred_min) & is.finite(dvpred_max) &
        abs(dvpred_min-dvpred_max)<=1e-8,dvpred_min,NA_real_)]
  out
}

prepare_gdc_chromosome <- function(shard, dv) {
  x <- read_tsv(shard, colClasses = "character")
  require_fields(x, c("source_line","CHROM","POS","REF","ALT","CHROM_19","POS_19","DVPred"), shard)
  setnames(x, c("CHROM", "POS", "REF", "ALT"), c("chr","pos","ref","alt"))
  x[, chr := chrom(chr)]
  x[, pos := suppressWarnings(as.integer(pos))]
  x[, c("ref", "alt") := .(toupper(ref), toupper(alt))]
  x[, split_alt := FALSE]
  x <- split_alt(x)
  x[, raw_key := paste_key(chr, pos, ref, alt)]
  x[, hg19_export_key := fifelse(is.finite(suppressWarnings(as.numeric(POS_19))) & !is.na(CHROM_19),
                                paste_key(chrom(CHROM_19), POS_19, ref, alt), NA_character_)]
  if (!nrow(x) || !all(x$chr %chin% chromosomes)) {
    return(list(all = data.table(), rejected = x[, .(source_line, raw_key, status = "noncanonical_contig")],
                qc = data.table(status = "noncanonical_contig", n = nrow(x))))
  }
  norm <- normalize_alleles(x$pos, x$ref, x$alt, genome38[[x$chr[1L]]])
  x[, c("pos","ref","alt","span_start","span_end","variant_type","status") := as.list(norm)]
  rejected <- x[status != "ok", .(source_line, raw_key, status)]
  qc <- x[, .N, by = status]
  setnames(qc, "N", "n")
  x <- x[status == "ok"]
  x[, status := NULL]
  if (!nrow(x)) return(list(all=x, rejected=rejected, qc=qc))
  x[, variant_key := paste_key(chr, pos, ref, alt)]
  fixed <- c("variant_key", "chr","pos","ref","alt","span_start","span_end","variant_type")
  annotations <- setdiff(names(x), fixed)
  # Collapse duplicate normalized alleles while retaining distinct source annotations.
  duplicate_keys <- x[, .N, by = variant_key][N > 1L, variant_key]
  if (length(duplicate_keys)) {
    all_rows <- x[variant_key %chin% duplicate_keys, lapply(.SD, unique_text), by=fixed, .SDcols=annotations]
    x <- rbindlist(list(x[!variant_key %chin% duplicate_keys], all_rows), use.names = TRUE)
  }
  x[, dvpred_gdc_score := {
    values <- suppressWarnings(as.numeric(DVPred))
    fifelse(is.finite(values) & values >= 0 & values <= 1, values, NA_real_)
  }]
  x <- merge(x, dv, by = "variant_key", all.x = TRUE, sort = FALSE)
  x[, dvpred_hg19_key_exact := FALSE]
  x[!is.na(hg19_export_key) & !is.na(dvpred_hg19_keys), dvpred_hg19_key_exact :=
      mapply(function(a,b) length(intersect(strsplit(a," | ",fixed=TRUE)[[1]],strsplit(b," | ",fixed=TRUE)[[1]]))>0L,
             hg19_export_key,dvpred_hg19_keys)]
  x[, dvpred_status := fcase(
    is.na(dvpred_hg19_keys) & is.na(dvpred_gdc_score), "no_mapped_DVPred_score",
    is.na(dvpred_hg19_keys), "GDC_score_only",
    is.na(dvpred_external_score) & !is.na(dvpred_min), "conflicting_DVPred_scores",
    is.na(dvpred_external_score), "DVPred_record_without_usable_score",
    is.na(dvpred_gdc_score), "filled_from_DVPred",
    abs(dvpred_gdc_score-dvpred_external_score) <= 1e-8, "scores_agree",
    default = "scores_differ")]
  x[, dvpred_score_preferred := fcoalesce(dvpred_gdc_score, dvpred_external_score)]
  setorder(x, pos, ref, alt)
  list(all = x, rejected = rejected, qc = qc)
}
