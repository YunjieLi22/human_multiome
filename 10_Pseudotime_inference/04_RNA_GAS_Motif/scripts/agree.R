# Hair cell pseudotime | Measure RNA and motif concordance along the trajectory.
for(l in c("IHC","OHC")){
 p=file.path("shared_data",l);u=readRDS(file.path(p,"inputs.rds"));old=read.csv(file.path(p,"RNA_markers_selected.csv"))
 m=subset(read.csv(file.path(p,"differential_motifs_all.csv")),reason%in%c("selected","outside_top30"))
 stopifnot(all(m$FDR<.05 & m$delta>=.25),!anyDuplicated(m$gene))
 m=m[order(-m$delta,m$FDR),]
 m$id=sub("_.*","",m$motif)
 m$symbol=m$gene
 for(i in seq_len(nrow(m))){
  sy=unique(na.omit(u$ann$symbol[u$ann$id==m$id[i]]))
  if(length(sy)==1 && nzchar(sy) && !m$gene[i]%in%intersect(rownames(u$r),rownames(u$g)))m$symbol[i]=sy
 }
 m$symbol[m$gene=="LINE4118"]="ZNF75C"
 multi=grepl("::|^EWSR1-FLI1$",m$gene)
 m$symbol[multi]=NA
 pull=function(a)a[match(m$symbol,rownames(a)),,drop=F]
 r=pull(u$r);g=pull(u$g)
 status=function(a)ifelse(multi,"composite",ifelse(is.na(a[,1]),"unmatched",ifelse(rowSums(a)==0,"zero","ok")))
 m$RNA=status(r);m$GAS=status(g)
 m$keep=m$RNA=="ok"&m$GAS=="ok"&!duplicated(m$symbol)
 write.csv(m,file.path(p,"candidates.csv"),row.names=F)
 print(c(l,nrow(m),sum(m$keep)))
 m=m[m$keep,]
 z=u$z[m$motif,];m$bin=max.col(z,ties.method="first")
 m=m[order(match(m$stage,unique(old$stage)),m$bin,-m$delta),]
 norm=function(x){a=x[m$symbol,];rownames(a)=m$motif;a/apply(a,1,max)}
 r=norm(u$r);g=norm(u$g);z=u$z[m$motif,];z=z-apply(z,1,min);z=z/apply(z,1,max)
 stopifnot(all(is.finite(z+r+g)))
 stopifnot(identical(dimnames(r),dimnames(g)),identical(dimnames(r),dimnames(z)),ncol(z)==10,!anyDuplicated(m$symbol))
 rho=function(a,b)diag(cor(t(a),t(b),method="spearman"))
 m$rho=rho(r,z);m$pearson=diag(cor(t(r),t(z)))
 m$min_loo=apply(sapply(1:10,function(i)rho(r[,-i],z[,-i])),1,min)
 m$RNA_GAS=rho(r,g);m$GAS_motif=rho(g,z)
 m$detected=rowSums(r>0)
 # Gene activity correlations are descriptive and do not enter this selection rule.
 m$agree=with(m,rho>=.5 & pearson>=.5 & min_loo>=.35 & detected>=5)
 m$agree[is.na(m$agree)]=FALSE
 write.csv(m,file.path(p,"scores.csv"),row.names=F)
 write.csv(m[m$agree,],file.path(p,"agree.csv"),row.names=F)
}
