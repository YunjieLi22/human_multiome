# Hearing-associated variants | Check small interval examples and consistency across exported overlap tables.

validate_small_cases <- function() {
  seq <- DNAString("CAAAACGTGTG")
  z <- normalize_alleles(c(2L,4L,5L,7L,7L),c("A","AA","A","G","C"),c("G","A","AA","A","A"),seq)
  stopifnot(identical(z$status,c("ok","ok","ok","ok","reference_mismatch")),
            identical(z$pos[1:4],c(2L,1L,1L,7L)), z$span_start[2L]==2L,
            z$span_end[2L]==2L, z$span_start[3L]==1L)
  vx <- data.table(chr="chr1",pos=9:14,ref="C",alt="A",variant_key=as.character(9:14),
                   span_start=9:14,span_end=9:14,variant_type="SNV")
  rg <- data.table(region_source="toy",source="p2g",raw_region="chr1:10-12",region="chr1:10-12",
                   chr="chr1",start1=10L,end1=12L,start2=11L,end2=13L)
  result <- candidate_overlaps(vx,rg)
  stopifnot(setequal(result[boundary_sensitive==FALSE,pos],11:12),
            setequal(result[boundary_sensitive==TRUE,pos],c(10L,13L)))
  test <- data.table(variant_key="v",target_gene=c("A","A","A","B"),region=c("s","x","p","p"),
        start1=c(10L,14L,9L,9L),end1=c(12L,16L,12L,12L),
        start2=c(10L,14L,10L,10L),end2=c(12L,16L,13L,13L),
        span_start=10L,span_end=15L,source=c("scenicplus_direct","scenicplus_direct","p2g","p2g"),
        p2g_fdr=c(NA,NA,0.04,0.3))
  test <- pair_regions(test)
  stopifnot(test[region=="s",partner_level]==2L,test[region=="x",partner_level]==1L,
            !any(test$target_gene=="B"))
  message_stage("Synthetic reference, repeat indel, boundary and link tests passed")
}

# Check consistency across the assembled tables after combining chromosomes.
validate_outputs <- function(variants, witnesses, links, cells, priority, detail, boundaries, coverage) {
  n <- function(x) uniqueN(x)
  both <- variants[hit_scenic & hit_p2g,.N]
  valid <- c(
    all_variant_keys_unique = nrow(variants)==n(variants$variant_key),
    variant_membership_union = variants[primary_candidate==TRUE,.N] ==
      variants[hit_scenic==TRUE,.N]+variants[hit_p2g==TRUE,.N]-both,
    all_links_have_provenance = all(!is.na(links$lineage)&nzchar(links$lineage)),
    links_unique = nrow(links)==n(links$link_key),
    stable_matches_overlap_both = all(witnesses$primary_hit & witnesses$alternate_hit) &&
      all(witnesses$span_start<=pmin(witnesses$end1,witnesses$end2) &
          witnesses$span_end>=pmax(witnesses$start1,witnesses$start2)),
    sensitivity_exclusive = all(xor(boundaries$primary_hit,boundaries$alternate_hit)),
    every_link_is_primary = all(links$variant_key %chin% variants[primary_candidate==TRUE,variant_key]),
    expected_source_lineage = all(!is.na(detail$source_row)&detail$source_row>=2L),
    mapped_coverage_reconciles = coverage[named_count=="mapped_DVPred_GRCh38",value] ==
      coverage[named_count=="shared_normalized_keys",value]+coverage[named_count=="DVPred_only_mapped_keys",value],
    all_core_links_ranked = priority[!is.na(link_key),.N]==nrow(links),
    ranked_supplementary_cCRE_only = all(priority[tier=="Supplementary",variant_key] %chin%
           variants[primary_candidate==FALSE,variant_key]),
    subtype_rows_traceable = !nrow(cells) || all(cells$variant_key %chin% variants$variant_key),
    source_interval_examples = all(vapply(split(detail,by="source"),function(b){
      z <- b[unique(round(seq(1,.N,length.out=min(.N,30L))))]
      all(z$span_end>=z$start1 & z$span_start<=z$end1 & z$span_end>=z$start2 & z$span_start<=z$end2)
    },logical(1L)))
  )
  checks <- data.table(check=names(valid),status=ifelse(valid,"PASS","FAIL"))
  write_table(checks,p("01_data_qc","validation.tsv"))
  if (!all(valid)) stop("Validation failed: ",paste(names(valid)[!valid],collapse=", "))
  checks
}
