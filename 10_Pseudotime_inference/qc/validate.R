# Hair cell pseudotime | Check paired figure files, resolution and consistent pseudotime assignments.
for(f in list.files(".",pattern="[.]R$",recursive=T,full.names=T))parse(f)
library(png)
for(l in c("IHC","OHC")){
 root=file.path("06_Final_figures",l)
 fs=list.files(root,pattern="[.]png$",full.names=T,recursive=T)
 stopifnot(length(fs)==18,all(file.size(sub("[.]png$",".pdf",fs))>1000),!any(grepl("IKZF2",fs)))
 d=read.csv(file.path("01_CCA",l,"plot_data/cells.csv"))
 stopifnot(identical(d,read.csv(file.path("02_SCORPIUS",l,"plot_data/cells.csv"))))
 for(k in c("03_RNA_GAS/%s/all_genes","03_RNA_GAS/%s/top200","04_RNA_GAS_Motif/%s")){
  f=file.path(sprintf(k,l),"plot_data")
  x=read.csv(file.path(f,"cells.csv"));i=match(d$cell_barcode,x$cell_barcode)
  stopifnot(all(x$bin10[i]==d$bin10),max(abs(x$pseudotime[i]-d$Pseudotime_CCA))<1e-9)
 }
 png(paste0("qc/",l,".png"),1200,1500)
 par(mfrow=c(5,4),mar=rep(0,4))
 for(f in fs){
 a=readPNG(f,native=T,info=T)
 info=attr(a,"info");print(list(f,dim(a),info$dpi))
 stopifnot(all(abs(info$dpi-600)<1))
 plot.new();rasterImage(a,0,0,1,1)
 }
 dev.off()
}
