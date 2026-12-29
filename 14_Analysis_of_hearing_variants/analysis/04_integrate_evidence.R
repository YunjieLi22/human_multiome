# Hearing-associated variants | Combine overlapping regions into candidate regulatory links.

pair_regions <- function(edges) {
  u <- unique(edges[!is.na(target_gene),.(variant_key,target_gene,region,start1,end1,
          stable_start=pmax(start1,start2),stable_end=pmin(end1,end2),span_start,span_end,source,p2g_fdr)])
  s <- unique(u[source!="p2g",.(variant_key,target_gene,scenic_region=region,s1=start1,e1=end1,
                                slo=stable_start,shi=stable_end,vlo=span_start,vhi=span_end)])
  b <- u[source=="p2g",.(partner_fdr=min_num(p2g_fdr)),by=.(variant_key,target_gene,p2g_region=region,
                              s2=start1,e2=end1,blo=stable_start,bhi=stable_end)]
  paired <- merge(s,b,by=c("variant_key","target_gene"),allow.cartesian=TRUE,sort=FALSE)
  if (!nrow(paired)) return(data.table(variant_key=character(),region=character(),target_gene=character(),
       partner_level=integer(),partner_regions=character(),partner_fdr=numeric()))
  paired[, partner_level := fcase(
    s1==s2 & e1==e2, 3L,
    pmax(slo,blo,vlo) <= pmin(shi,bhi,vhi), 2L,
    default=1L)]
  rbindlist(list(
    paired[,.(variant_key,target_gene,region=scenic_region,partner_region=p2g_region,partner_level,partner_fdr)],
    paired[,.(variant_key,target_gene,region=p2g_region,partner_region=scenic_region,partner_level,partner_fdr)]))[
      , .(partner_regions=unique_text(partner_region),partner_fdr=min_num(partner_fdr[partner_level>=2L])),
        by=.(variant_key,target_gene,region,partner_level)][order(-partner_level)][
      , .SD[1L],by=.(variant_key,target_gene,region)]
}

# Combine evidence at the link level before assigning cell subtypes.
integrate_links <- function(detail) {
  if (!nrow(detail)) return(data.table())
  edges <- detail[source!="celltype_ccre" & !is.na(target_gene)]
  if (!nrow(edges)) return(data.table())
  peers <- pair_regions(edges)
  links <- edges[, .(
    chr=chr[1L], span_start=span_start[1L],span_end=span_end[1L],
    region_start=start1[1L],region_end=end1[1L],
    stable_start=max(pmax(start1,start2)),stable_end=min(pmin(end1,end2)),
    source_regions=unique_text(paste(source,raw_region,sep="|")),
    scenic_direct=any(source=="scenicplus_direct"),
    scenic_extended=any(source=="scenicplus_extended"), p2g=any(source=="p2g"),
    TFs=unique_text(TF),eregulons=unique_text(eregulon), regulation=unique_text(regulation),
    p2g_correlation=max_num(p2g_correlation), p2g_fdr=min_num(p2g_fdr),
    scenic_triplet_rank=as.numeric(min_num(triplet_rank)),
    lineage=unique_text(paste(source,source_row,sep="#"))
  ),keyby=.(variant_key,region,target_gene)]
  links <- merge(links,peers,by=c("variant_key","region","target_gene"),all.x=TRUE,sort=FALSE)
  links[, shared_support := !is.na(partner_level) & partner_level>=2L]
  links[, support_type := fcase(partner_level==3L,"exact_region_same_gene",
                    partner_level==2L,"overlapping_regions_same_gene",
                    partner_level==1L,"same_gene_only",default="single_method")]
  links[, best_p2g_fdr := fcoalesce(pmin(p2g_fdr,partner_fdr,na.rm=TRUE),p2g_fdr,partner_fdr)]
  links[, p2g_fdr_lt_0_05 := !is.na(best_p2g_fdr) & best_p2g_fdr<0.05]
  links[, link_key:=paste(variant_key,region,target_gene,sep="|")]
  links
}
