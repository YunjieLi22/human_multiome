# Hair cell pseudotime | Estimate moving averages and local regression curves for the primary TF panel.
library(Seurat)
u=list(tf=strsplit("TBX2 REST NR6A1 NR3C2 PBX3 GATA3 TCF4 PBX1 ISL1 HES6 LMX1A INSM1"," ")[[1]])
s=list(map=read.csv("shared_data/TF_motifs.csv"))
s$z=readRDS("shared_data/all_motif_Zscores.rds")[s$map$motif,]
u$g=readRDS("shared_data/gene_activity_normalized.rds")[u$tf,]
for(l in c("IHC","OHC")){
 d=read.csv(file.path("shared_data",l,"cells.csv"));ids=d$cell_barcode;x=d$pseudotime
 o=readRDS(file.path("01_CCA",l,paste0(l,"_CCA.rds")))
 u$r=LayerData(o,assay="RNA",layer="counts")[u$tf,]
 h=if(l=="IHC")62 else 203
 path=file.path("05_TF_curves",l,"plot_data")
 write.csv(t(s$z[,ids]),file.path(path,"motif_Z.csv"))
 write.csv(s$map,file.path(path,"motifs.csv"),row.names=F)
 series=function(y,signal){
  i=seq_along(x);a=pmax(1,i-h);b=pmin(length(x),i+h)
  # Cumulative sums allow the window to shrink near either trajectory endpoint.
  cs=c(0,cumsum(y));m=(cs[b+1]-cs[a])/(b-a+1)
  v=if(signal=="Motif")m-min(m) else m
  if(max(v)>0)v=v/max(v)
  sm=function(y)as.numeric(predict(loess(y~x,degree=1,span=.3),data.frame(x=x)))
  data.frame(cell=ids,time=x,signal,raw=y,mean=m,normalized=v,fit=sm(v),signed_fit=sm(m))
 }
 out=do.call(rbind,lapply(u$tf,function(t){
  z=s$z[s$map$gene==t,ids,drop=F]
  z=z[apply(z,1,function(v)all(is.finite(v))),,drop=F]
  data.frame(gene=t,rbind(series(u$g[t,ids],"GAS"),series(u$r[t,ids],"RNA"),
    if(nrow(z))series(apply(z,2,median),"Motif")))
 }))
 stopifnot(all(is.finite(out$fit)))
 data.table::fwrite(out,file.path(path,"curves.csv"))
}
