# Hair cell pseudotime | Generate the additional curves required for selected TFs including ATOH1.
library(Seurat)
u=list(tf=strsplit("ATOH1 POU4F3 LHX3 CUX2 EMX2 POU4F1 ETV3 ETV5"," ")[[1]])
map=read.csv("shared_data/motif_annotation.csv");map$label=map$gene;map$gene=sub("[(]VAR[.][0-9]+[)]$","",map$gene);s=list(map=subset(map,gene%in%u$tf))
s$z=readRDS("shared_data/all_motif_Zscores.rds")[s$map$motif,]
u$g=readRDS("shared_data/gene_activity_normalized.rds")[u$tf,]
for(l in c("IHC","OHC")){
 d=read.csv(file.path("shared_data",l,"cells.csv"));ids=d$cell_barcode;x=d$pseudotime
 o=readRDS(file.path("01_CCA",l,paste0(l,"_CCA.rds")))
 u$r=LayerData(o,assay="RNA",layer="counts")[u$tf,]
 h=if(l=="IHC")62 else 203
 path=file.path("05_TF_curves",l,"additional8/plot_data")
 dir.create(path,recursive=TRUE,showWarnings=FALSE)
 write.csv(t(s$z[,ids]),file.path(path,"motif_Z.csv"))
 write.csv(s$map,file.path(path,"motifs.csv"),row.names=F)
 series=function(y,signal){
  i=seq_along(x);a=pmax(1,i-h);b=pmin(length(x),i+h)
  cs=c(0,cumsum(y));m=(cs[b+1]-cs[a])/(b-a+1)
  # Shift signed motif scores before normalizing the moving average.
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
 xy=read.csv(file.path("01_CCA",l,"plot_data/cells.csv"))
 xy=xy[match(ids,xy$cell_barcode),]
 stopifnot(identical(ids,xy$cell_barcode),all(table(out$gene,out$signal)==length(ids)))
 rna=LayerData(o,assay="RNA",layer="data")[u$tf,ids]
 df=do.call(rbind,lapply(u$tf,function(t)data.frame(gene=t,xy,RNA=as.numeric(rna[t,]),GAS=as.numeric(u$g[t,ids]),Motif=apply(s$z[s$map$gene==t,ids,drop=F],2,median))))
 stopifnot(all(is.finite(df$RNA+df$GAS+df$Motif)))
 print(l);print(aggregate(cbind(RNA,GAS,Motif)~gene,df,function(x)sum(x!=0)))
 dest=file.path("tmp",l,"plot_data")
 dir.create(dest,recursive=TRUE,showWarnings=FALSE)
 data.table::fwrite(df,file.path(dest,"umap.csv"))
 file.copy(file.path(path,c("motifs.csv","motif_Z.csv")),dest,overwrite=TRUE)
}
