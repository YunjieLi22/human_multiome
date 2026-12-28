# Hair cell pseudotime | Summarize RNA, gene activity and motif scores in ten ordered bins.
library(Seurat);library(Signac);library(Matrix)
o=readRDS(Sys.getenv("COCHLEA_RDS"))
r=LayerData(o,assay="RNA",layer="counts")
g=readRDS("shared_data/gene_activity_normalized.rds")
for(l in c("IHC","OHC")){
 d=read.csv(file.path("shared_data",l,"cells.csv"))
 ids=d$cell_barcode
 # Inverse bin sizes convert matrix multiplication into within-bin means.
 b=sparseMatrix(i=seq_along(ids),j=d$bin10,x=1/as.numeric(table(d$bin10))[d$bin10])
 colnames(b)=sprintf("B%02d",1:10)
 x=r[,ids]
 rn=log1p(x%*%Diagonal(x=10000/colSums(x)))%*%b
 rownames(rn)=rownames(r)
 ga=g[,ids]%*%b
 a=as.data.frame(Annotation(o[["peaks"]]))
 ann=unique(data.frame(id=sub("[.].*","",a$gene_id),symbol=a$gene_name))
 z=as.matrix(readRDS("shared_data/all_motif_Zscores.rds")[,ids]%*%b)
 saveRDS(list(r=as.matrix(rn),g=as.matrix(ga),ann=ann,z=z),file.path("shared_data",l,"inputs.rds"))
}
