# Hair cell pseudotime | Assemble curated heatmap rows and the three selected TF curves.
genes=setNames(strsplit(readLines("genes.txt")," "),c("IHC","OHC"))
tf=c("ATOH1","POU4F3","LHX3")
for(l in names(genes)){
 p=file.path(l,"RNA_GAS_Motif/plot_data")
 dir.create(p,recursive=TRUE,showWarnings=FALSE)
 src=file.path("../shared_data",l)
 u=readRDS(file.path(src,"inputs.rds"))
 stopifnot(file.copy(file.path("../04_RNA_GAS_Motif",l,"plot_data","cells.csv"),p,overwrite=TRUE))
 stopifnot(file.copy("../00_config/cell_colors.csv",p,overwrite=TRUE))
 a=read.csv(file.path(src,"scores.csv"))
 g=genes[[l]]
 # The displayed list comes from genes.txt and can include genes outside the agreement cutoff.
 m=a[match(g,a$symbol),];m$display_gene=g
 stopifnot(!anyNA(m$symbol),!anyDuplicated(g),identical(m$symbol,g),length(unique(m$stage))==length(rle(m$stage)$values))
 write.csv(m,file.path(p,"gene_order.csv"),row.names=F)
 for(k in c("RNA","GAS","Motif")){
  x=switch(k,RNA=u$r[g,],GAS=u$g[g,],Motif=u$z[m$motif,])
  rownames(x)=g
  write.csv(x,file.path(p,paste0(k,"_mean.csv")))
  if(k=="Motif")x=x-apply(x,1,min)
  x=x/apply(x,1,max)
  ref=as.matrix(read.csv(file.path("../04_RNA_GAS_Motif",l,"plot_data",paste0(k,".csv")),row.names=1))
  same=intersect(g,rownames(ref))
  stopifnot(all(is.finite(x)),max(abs(ref[same,]-x[same,]))<1e-9)
  write.csv(x,file.path(p,paste0(k,".csv")))
 }
 print(l);print(table(m$stage))
 q=file.path(l,"TF_curves/plot_data")
 dir.create(q,recursive=TRUE,showWarnings=FALSE)
 src=file.path("../05_TF_curves",l,"additional8/plot_data")
 d=read.csv(file.path(src,"curves.csv"))
 d=do.call(rbind,lapply(tf,function(t)d[d$gene==t,]))
 stopifnot(identical(unique(d$gene),tf),all(table(d$gene,d$signal)==if(l=="IHC")1240 else 4063))
 write.csv(d,file.path(q,"curves.csv"),row.names=F)
 write.csv(subset(read.csv(file.path(src,"motifs.csv")),gene%in%tf),file.path(q,"motifs.csv"),row.names=F)
}
