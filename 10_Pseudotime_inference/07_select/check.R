# Hair cell pseudotime | Inspect selected image pairs and assemble a two-lineage preview.
png("preview.png",1000,590)
par(mar=rep(0,4))
plot.new()
for(i in 1:2){
 l=c("IHC","OHC")[i]
 for(ext in c("pdf","png")){
 fs=list.files(l,paste0("[.]",ext,"$"),recursive=T,full.names=T)
 stopifnot(length(fs)==5,all(file.size(fs)>1000))
 }
 x=(i-1)/2
 rasterImage(png::readPNG(file.path(l,"RNA_GAS_Motif/RNA_GAS_Motif.png"),native=T),x,.34,x+.5,1)
 rasterImage(png::readPNG(file.path(l,"TF_curves/TF_curves_3.png"),native=T),x,0,x+.5,.32)
}
dev.off()
