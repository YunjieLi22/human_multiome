# Hearing-associated variants | Summarize motif evidence across linked variants and target genes.
library(data.table)
setDTthreads(8)
out <- "results/p2g_motif"
v <- fread(file.path(out,"variants.csv"))
paths <- sprintf("tmp/p2g_by_variant/%03d.rds",1:94)
stopifnot(all(file.exists(paths)))
d <- rbindlist(lapply(paths,readRDS))
print(names(d))
print(d[,.N,by=effect])
stopifnot(all(d$variant_key %in% v[status=="scanned",variant_key]),all(c("score_alt","score_ref") %in% names(d)))
p <- fread("results/disease_supported/csv/p2g.csv",select=c("variant_key","subtype","difference_open"))
p <- unique(p[difference_open==TRUE,.(variant_key,subtype)])
rna <- fread(cmd="gzip -dc rna_donor.tsv.gz",tmpdir="tmp")
active <- rna[n_cells>=20 & detection_fraction>=.05,.(n=uniqueN(replicate)),by=.(TF=toupper(feature),subtype)][n>=2]
expressed <- merge(p,active,by="subtype",allow.cartesian=TRUE)
d[,expressed_subtypes:=""]
e <- expressed[unique(d[,.(variant_key,TF)]),on=.(variant_key,TF),nomatch=0L][,.(labels=paste(sort(unique(subtype)),collapse=" | ")),by=.(variant_key,TF)]
d[e,on=.(variant_key,TF),expressed_subtypes:=i.labels]
d[, `:=`(score_difference=score_alt-score_ref,delta_pct=pct_alt-pct_ref,
         variant_interval_strand=paste0(sub(":.*","",variant_key),":",start,"-",end,"(",strand,")"))]
d[,effect_direction:=fcase(delta_pct>0,"gain",delta_pct<0,"loss",default="unchanged")]
d[, `:=`(strength=match(effect,c("strong","weak","neutral")),magnitude=abs(delta_pct))]
stopifnot(!anyNA(d$strength))
setorder(d,variant_key,strength,-magnitude,TF,motif_ID,start)
d[,c("strength","magnitude"):=NULL]
d[v,on="variant_key",coordinate_status:=ifelse(nchar(i.ref)==1 & nchar(i.alt)==1,"SNV_anchor","indel_anchor")]
setnames(d,c("start","end"),c("package_start","package_end"))
fwrite(d,file.path(out,"motif_sites.csv.gz"))
collapse <- function(x) paste(sort(unique(x[!is.na(x) & nzchar(x)])),collapse=" | ")
counts <- d[,.(motif_hits=.N,strong_TFs=collapse(TF[effect=="strong"]),
  strong_TF_count=uniqueN(TF[effect=="strong" & !is.na(TF) & nzchar(TF)]),
  strong_expressed_TFs=collapse(TF[effect=="strong" & nzchar(expressed_subtypes)])),by=variant_key]
top <- unique(d,by="variant_key")[,.(variant_key,motif_TF=TF,motif_ID,variant_interval_strand,source,score_ref,score_alt,score_difference,pct_ref,pct_alt,delta_pct,effect,effect_direction,expressed_subtypes,coordinate_status)]
s <- merge(v[,.(variant_key,motif_scan_status=status)],counts,by="variant_key",all.x=TRUE)
s[motif_scan_status=="scanned" & is.na(motif_hits),`:=`(motif_scan_status="no_hit",motif_hits=0L,strong_TF_count=0L)]
s <- merge(s,top,by="variant_key",all.x=TRUE)
stopifnot(nrow(s)==9515,sum(s$motif_hits,na.rm=TRUE)==nrow(d))
print(s[, .N, by=.(motif_scan_status,effect)])
print(s[!is.na(strong_expressed_TFs) & nzchar(strong_expressed_TFs),.N])
fwrite(s,file.path(out,"summary.csv"),bom=TRUE)

