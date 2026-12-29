# Hearing-associated variants | Harmonize P2G, SCENIC+ and subtype cCRE interval annotations.

parse_regions <- function(x, id_column, label, scenic = FALSE) {
  id <- as.character(x[[id_column]])
  valid <- !is.na(id) & grepl("^chr[^:]+:[0-9]+-[0-9]+$", id)
  parts <- tstrsplit(fifelse(valid, id, "chrInvalid:0-0"), "[:-]")
  x[, c("chr","raw_start","raw_end") := .(chrom(parts[[1L]]), as.integer(parts[[2L]]), as.integer(parts[[3L]]))]
  # Keep both coordinate conventions so boundary-sensitive overlaps remain identifiable.
  x[, raw_region := id]
  x[, start1 := if(scenic) raw_start + 1L else pmax(1L, raw_start)]
  x[, end1 := raw_end]
  x[, start2 := if(scenic) pmax(1L, raw_start) else raw_start + 1L]
  x[, end2 := if(scenic) raw_end else raw_end + 1L]
  x[, valid_region := valid & chr %chin% chromosomes & raw_end > raw_start &
      pmax(end1, end2) <= chr_length[chr]]
  x[, region := paste0(chr, ":", start1, "-", end1)]
  x[, source_row := .I + 1L]
  x
}

prepare_regions <- function() {
  p2 <- read_xlsx(file.path(data_dir,"Epithelial_P2G.xlsx"),"Gene-cCREs linkages")
  cc_file <- file.path(data_dir,"Epithelial cell type-specific cCERs and genes.xlsx")
  cc <- read_xlsx(cc_file, "Epithelial cell-specific cCREs")
  expr <- read_xlsx(cc_file, "Epithelial cell-specific genes")
  ds <- read_tsv(file.path(scenic_dir,"eRegulon_direct.tsv"))
  es <- read_tsv(file.path(scenic_dir,"eRegulons_extended.tsv"))
  require_fields(p2,c("peak","gene","Correlation","FDR"),"P2G")
  require_fields(cc,c("peak_id","seqnames","start","end","Group","nearestGene","peakType","mlog10p","distToGeneStart"),"cCRE")
  require_fields(expr,c("gene","Cell_type","normalized_expression"),"Expression workbook")
  p2 <- parse_regions(p2, "peak", "P2G")
  cc <- parse_regions(cc, "peak_id", "cCRE")
  cc[, valid_region := valid_region & !is.na(Group) & Group != "" &
       chr == chrom(seqnames) & raw_start == start & raw_end == end]
  p2[, valid_region := valid_region & !is.na(gene) & gene != ""]
  qc <- rbindlist(list(
    p2[, .(source="p2g",read=.N,valid=sum(valid_region %in% TRUE),FDR_lt_0_05=sum(valid_region & FDR < .05,na.rm=TRUE))],
    cc[, .(source="celltype_ccre",read=.N,valid=sum(valid_region %in% TRUE),FDR_lt_0_05=NA_integer_)]
  ))
  p2 <- p2[valid_region %in% TRUE, .(source="p2g", chr, region, raw_region, start1,end1,start2,end2,
            source_row, target_gene=trimws(gene), p2g_correlation=as.numeric(Correlation),p2g_fdr=as.numeric(FDR))]
  cc <- cc[valid_region %in% TRUE, .(source="celltype_ccre", chr, region, raw_region,start1,end1,start2,end2,
            source_row, subtype=trimws(Group), ccre_type=peakType, nearest_gene=nearestGene,
            ccre_mlog10p=as.numeric(mlog10p), ccre_tss_distance=as.numeric(distToGeneStart))]
  parse_scenic <- function(z, name) {
    require_fields(z,c("Region","Gene","TF","eRegulon_name","importance_R2G","rho_R2G",
                         "importance_TF2G","rho_TF2G","triplet_rank","is_extended","regulation"),name)
    z <- parse_regions(z, "Region", name, TRUE)
    z[, valid_region := valid_region & !is.na(Gene) & !is.na(TF) & !is.na(eRegulon_name)]
    q <- z[, .(source=name,read=.N,valid=sum(valid_region %in% TRUE),FDR_lt_0_05=NA_integer_)]
    z <- z[valid_region %in% TRUE, .(source=name,chr,region,raw_region,start1,end1,start2,end2,source_row,
       target_gene=trimws(Gene),TF=trimws(TF),eregulon=eRegulon_name,is_extended=as.logical(is_extended),
       importance_R2G,rho_R2G,importance_TF2G,rho_TF2G,triplet_rank,regulation)]
    list(rows=z,qc=q)
  }
  d <- parse_scenic(ds,"scenicplus_direct")
  e <- parse_scenic(es,"scenicplus_extended")
  all <- rbindlist(list(d$rows,e$rows,p2,cc), use.names=TRUE, fill=TRUE)
  all[, region_source := paste(source, raw_region, sep="|")]
  grid <- unique(all[, .(region_source, source, chr, region, raw_region, start1,end1,start2,end2)])
  expr <- expr[!is.na(gene) & !is.na(Cell_type), .(normalized_expression=max_num(normalized_expression),
                    gene_listed=TRUE), by=.(gene=trimws(gene),subtype=trimws(Cell_type))]
  a <- read_xlsx(file.path(scenic_dir, "SCENICplus_heatmap_data.xlsx"), "Long_format")
  require_fields(a,c("scRNA_counts:subtype","direct_gene_based_AUC","eRegulon_name","direct_region_based_AUC"),"AUC")
  auc <- a[!is.na(eRegulon_name), .(gene_auc=max_num(direct_gene_based_AUC), region_auc=max_num(direct_region_based_AUC)),
             by=.(eregulon=eRegulon_name, subtype=trimws(get("scRNA_counts:subtype")))]
  write_table(rbindlist(list(qc,d$qc,e$qc)),p("01_data_qc","regulatory_input_counts.tsv"))
  write_table(grid,p("01_data_qc","region_coordinate_dictionary.tsv.gz"))
  list(regions=all, grid=grid, expression=expr, auc=auc)
}
