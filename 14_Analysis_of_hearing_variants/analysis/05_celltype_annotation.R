# Hearing-associated variants | Associate candidate links with subtype-specific regulatory evidence.

annotate_subtypes <- function(detail, links, inputs) {
  if (!nrow(detail)) return(data.table())
  cc <- detail[source=="celltype_ccre"]
  if (!nrow(cc)) return(data.table())
  core <- unique(detail[source!="celltype_ccre",variant_key])
  only <- cc[!variant_key %chin% core,
    .(variant_key,region,target_gene=NA_character_,link_key=NA_character_,subtype,TF=NA_character_,
      eregulon=NA_character_,ccre_region=region,ccre_type,ccre_mlog10p,nearest_gene,ccre_tss_distance)]
  typed <- data.table()
  if (nrow(links)) {
    loci <- unique(links[,.(variant_key,region,target_gene,link_key,stable_start,stable_end,span_start,span_end)])
    ccre_map <- unique(cc[,.(variant_key,subtype,ccre_region=region,ccre_lo=pmax(start1,start2),
        ccre_hi=pmin(end1,end2),ccre_type,ccre_mlog10p,nearest_gene,ccre_tss_distance)])
    typed <- merge(loci,ccre_map,by="variant_key",allow.cartesian=TRUE,sort=FALSE)
    typed <- typed[pmax(stable_start,ccre_lo,span_start) <= pmin(stable_end,ccre_hi,span_end)]
    typed[, c("stable_start","stable_end","ccre_lo","ccre_hi","span_start","span_end"):=NULL]
    scenic <- unique(detail[!is.na(TF)&!is.na(target_gene),.(variant_key,region,target_gene,TF,eregulon)])
    typed <- merge(typed,scenic,by=c("variant_key","region","target_gene"),all.x=TRUE,allow.cartesian=TRUE,sort=FALSE)
  }
  out <- rbindlist(list(typed,only),use.names=TRUE)
  if (!nrow(out)) return(out)
  target <- copy(inputs$expression)
  setnames(target,c("gene","normalized_expression","gene_listed"),
      c("target_gene","target_normalized_expression","target_gene_listed"))
  tf <- copy(inputs$expression)
  setnames(tf,c("gene","normalized_expression","gene_listed"),c("TF","TF_normalized_expression","TF_gene_listed"))
  out <- merge(out,target,by=c("subtype","target_gene"),all.x=TRUE,sort=FALSE)
  out <- merge(out,tf,by=c("subtype","TF"),all.x=TRUE,sort=FALSE)
  out <- merge(out,inputs$auc,by=c("subtype","eregulon"),all.x=TRUE,sort=FALSE)
  out[, target_gene_listed := target_gene_listed %in% TRUE]
  out[, TF_gene_listed := TF_gene_listed %in% TRUE]
  unique(out)
}
