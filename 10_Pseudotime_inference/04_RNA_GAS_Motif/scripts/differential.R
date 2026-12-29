# Hair cell pseudotime | Compare stage-specific motif signals with batch adjustment.
library(limma)
means=function(x,f) t(rowsum(t(x),f)/as.numeric(table(f)))
differential=function(x,d,st,map,valid){
 d$stage=factor(d$stage,st)
 f=interaction(d$batch,d$stage,drop=T)
 g=d[match(levels(f),f),c("batch","stage")]
 g$n=as.integer(table(f))
 g$use=g$n>=10 & g$batch%in%names(which(table(g$batch[g$n>=10])>=2))
 write.csv(g,"groups.csv",row.names=F)
 # Retain batches represented across stages to support within-batch comparisons.
 design=model.matrix(~batch+stage,g[g$use,])
 stopifnot(qr(design)$rank==ncol(design))
 contrasts=rbind(matrix(0,ncol(design)-2,3),(diag(3)*1.5-.5)[2:3,])
 fit=eBayes(contrasts.fit(lmFit(means(x[valid,],f)[,g$use],design),contrasts))
 all=do.call(rbind,lapply(1:3,function(i){
  a=map;a$stage=st[i];a$delta=a$p=a$FDR=NA_real_
  a$delta[valid]=fit$coefficients[,i];a$p[valid]=fit$p.value[,i]
  a$FDR[valid]=p.adjust(a$p[valid],"BH")
  a$reason=ifelse(!valid,"nonfinite_or_constant",ifelse(a$FDR<.05 & a$delta>=.25,"eligible","threshold"))
  a
 }))
 idx=which(all$reason=="eligible")
 idx=idx[order(-all$delta[idx],all$FDR[idx],all$motif[idx])]
 dup=duplicated(all$gene[idx]);all$reason[idx[dup]]="lower_effect"
 idx=idx[!dup]
 all$reason[idx]="selected"
 write.csv(all,"differential_motifs_all.csv",row.names=F)
 sel=all[all$reason=="selected",]
 print(table(factor(sel$stage,st)));print(sel$gene)
 sel
}
z=readRDS("shared_data/all_motif_Zscores.rds")
map=read.csv("shared_data/motif_annotation.csv")
map$label=map$gene;map$gene=sub("[(]VAR[.][0-9]+[)]$","",map$gene)
root=getwd()
for(l in c("IHC","OHC")){
 setwd(file.path(root,"shared_data",l))
 d=read.csv("cells.csv");st=unique(read.csv("RNA_markers_selected.csv")$stage)
 x=z[,d$cell_barcode]
 differential(x,d,st,map,apply(x,1,function(y)all(is.finite(y))&&sd(y)>0))
 setwd(root)
}
