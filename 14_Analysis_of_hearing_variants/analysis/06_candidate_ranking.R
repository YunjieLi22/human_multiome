# Hearing-associated variants | Rank candidate links using their variant and subtype annotations.

rank_candidates <- function(links, subtype_evidence, variants) {
  cell <- if(nrow(subtype_evidence)) subtype_evidence[!is.na(link_key),
    .(matched_subtypes=unique_text(subtype),target_supported_subtypes=unique_text(subtype[target_gene_listed]),
      subtype_support=any(target_gene_listed),TF_expression_support=any(TF_gene_listed),
      best_gene_auc=max_num(gene_auc),best_region_auc=max_num(region_auc)),by=link_key] else
    data.table(link_key=character(),matched_subtypes=character(),target_supported_subtypes=character(),
               subtype_support=logical(),TF_expression_support=logical(),best_gene_auc=numeric(),best_region_auc=numeric())
  candidate <- merge(links,cell,by="link_key",all.x=TRUE,sort=FALSE)
  candidate[, subtype_support:=subtype_support %in% TRUE]
  candidate[, TF_expression_support:=TF_expression_support %in% TRUE]
  candidate[, tier:=fcase(shared_support & subtype_support,"Tier 1",
                    shared_support | subtype_support,"Tier 2", default="Tier 3")]
  candidate[, priority_reason:=fcase(shared_support & subtype_support,"Two methods, cCRE and target gene supported in same subtype",
                      shared_support,"Two methods support corresponding region and target",
                      subtype_support,"cCRE and target gene supported in same subtype",
                      default="Predicted regulatory connection")]
  if(nrow(subtype_evidence)) {
    supp <- subtype_evidence[is.na(link_key),.(matched_subtypes=unique_text(subtype)),by=.(variant_key,region)]
    supp[, c("tier","priority_reason"):=.( "Supplementary","Cell type-specific cCRE overlap")]
    candidate <- rbindlist(list(candidate,supp),use.names=TRUE,fill=TRUE)
  }
  variant_cols <- c("variant_key","dbSNP","SYMBOL","Consequence","Impact","DVD_pathogenicity",
      "Clinvar_CLNSIG","Phenotype_dvd","Phenotype_clinvar","gnomAD_AF","dvpred_score_preferred")
  candidate <- merge(candidate,variants[,..variant_cols],by="variant_key",all.x=TRUE,sort=FALSE)
  candidate[, tier_order:=match(tier,c("Tier 1","Tier 2","Tier 3","Supplementary"))]
  setorderv(candidate,c("tier_order","TF_expression_support","best_gene_auc","best_region_auc","best_p2g_fdr",
                    "scenic_triplet_rank","variant_key","region","target_gene"),
                    c(1L,-1L,-1L,-1L,1L,1L,1L,1L,1L),na.last=TRUE)
  candidate[, tier_order:=NULL]
  candidate[, priority_rank:=.I]
  setcolorder(candidate,c("priority_rank","tier","priority_reason"))
  candidate
}

# Keep the variant summary separate from rankings of individual links.
summarize_variants <- function(selected, witnesses, links, cells) {
  flags <- unique(witnesses[,.(variant_key,source)])
  methods <- dcast(flags,variant_key~source,fun.aggregate=length,value.var="source")
  for(name in c("scenicplus_direct","scenicplus_extended","p2g","celltype_ccre")) {
    if(!name %in% names(methods)) methods[, (name):=0L]
    methods[, (name):=get(name)>0L]
  }
  methods[, scenic := scenicplus_direct | scenicplus_extended]
  setnames(methods,c("scenicplus_direct","scenicplus_extended","p2g","celltype_ccre","scenic"),
            c("hit_direct","hit_extended","hit_p2g","hit_ccre","hit_scenic"))
  out <- merge(selected,methods,by="variant_key",sort=FALSE)
  out[, primary_candidate := hit_scenic | hit_p2g]
  locus <- unique(witnesses[,.(variant_key,region)])
  out <- merge(out,locus[,.(region_count=.N),by=variant_key],by="variant_key",sort=FALSE)
  linkstats <- links[,.(link_count=.N,target_gene_count=uniqueN(target_gene),
                            target_genes=unique_text(target_gene), shared_link=any(shared_support)),by=variant_key]
  out <- merge(out,linkstats,by="variant_key",all.x=TRUE,sort=FALSE)
  out[is.na(link_count),c("link_count","target_gene_count","shared_link"):=.(0L,0L,FALSE)]
  if(nrow(cells)) out <- merge(out,cells[,.(subtypes=unique_text(subtype)),by=variant_key],
                             by="variant_key",all.x=TRUE,sort=FALSE)
  out
}
