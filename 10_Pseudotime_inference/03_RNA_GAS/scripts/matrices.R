# Hair cell pseudotime | Assemble aligned matrices for the full, top-marker and concordant gene sets.
for(l in c("IHC","OHC")){
 src=file.path("shared_data",l)
 u=readRDS(file.path(src,"inputs.rds"))
 ref=read.csv(file.path(src,"RNA_markers_all.csv"))
 top=read.csv(file.path(src,"RNA_markers_selected.csv"))
 stages=unique(top$stage)
 for(k in c("all_genes","top200","agree")){
 tri=k=="agree"
 p=if(tri)file.path("04_RNA_GAS_Motif",l,"plot_data") else file.path("03_RNA_GAS",l,k,"plot_data")
 dir.create(p,recursive=T,showWarnings=F)
 if(tri){
  d=read.csv(file.path(src,"scores.csv"))
  m=d[which(d$rho>=.5 & d$pearson>=.5 & d$min_loo>=.35 & d$detected>=5),]
  stopifnot(identical(m$motif,read.csv(file.path(src,"agree.csv"))$motif),nrow(m)==if(l=="IHC")56 else 61)
  genes=m$symbol
  file.copy(file.path(src,c("scores.csv","candidates.csv")),p,overwrite=T)
 }else{
  m=ref[ref$exclusion%in%if(k=="all_genes")c("","outside_top200") else "",]
  m$exclusion=NULL
  if(k=="top200")stopifnot(setequal(m$gene,top$gene),all(table(m$stage)==200))
  m$peak=max.col(u$r[m$gene,],ties.method="first")
  m=m[order(match(m$stage,stages),m$peak,m$gene,method="radix"),]
  genes=m$gene
 }
 stopifnot(!anyDuplicated(genes))
 print(list(l,k,table(m$stage)))
 m$display_gene=genes
 write.csv(m,file.path(p,"gene_order.csv"),row.names=F)
 a=list(RNA=u$r[genes,],GAS=u$g[genes,])
 if(tri)a$Motif=u$z[m$motif,]
 for(n in names(a)){
  x=a[[n]];rownames(x)=genes
  write.csv(x,file.path(p,paste0(n,"_mean.csv")))
  # Shift signed motif values before scaling each row to its own maximum.
  if(n=="Motif")x=x-apply(x,1,min)
  x=x/apply(x,1,max)
  stopifnot(all(is.finite(x)),ncol(x)==10,all(x>=0 & x<=1))
  write.csv(x,file.path(p,paste0(n,".csv")))
 }
 cells=read.csv(file.path(src,"cells.csv"));cells$bin20=NULL
 write.csv(cells,file.path(p,"cells.csv"),row.names=F)
 }
}
