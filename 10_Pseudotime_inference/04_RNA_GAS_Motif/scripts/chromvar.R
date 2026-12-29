# Hair cell pseudotime | Estimate motif accessibility deviations from the paired peak count matrix.
library(Signac);library(Seurat)
library(chromVAR);library(TFBSTools);library(BSgenome.Hsapiens.UCSC.hg38)
library(SummarizedExperiment);library(Matrix)
BiocParallel::register(BiocParallel::MulticoreParam(9))
set.seed(42)
data(human_pwms_v2,package="chromVARmotifs")
p=human_pwms_v2
print(head(names(p)));print(head(name(p)))
o=readRDS(Sys.getenv("COCHLEA_RDS"));ids=unlist(lapply(c("IHC","OHC"),function(l)read.csv(file.path("shared_data",l,"cells.csv"))$cell_barcode));u=list(a=list(counts=SeuratObject::LayerData(o,assay="peaks",layer="counts")[,ids],ranges=granges(o[["peaks"]])))
id=function(p) toupper(sub("^.*_","",name(p)))
library(JASPAR2020)
q=getMatrixSet(JASPAR2020,list(species=9606,collection="CORE"))
q=q[!toupper(name(q))%in%toupper(name(p))]
map=data.frame(gene=c(toupper(name(p)),toupper(name(q))),motif=make.unique(c(names(p),names(q))),source=rep(c("human_pwms_v2","JASPAR2020"),c(length(p),length(q))),row.names=NULL)
p=c(p,toPWM(q));names(p)=map$motif
print(table(map$source))
x=u$a$counts;gr=u$a$ranges
ok=rowSums(x>0)>=10 & as.character(seqnames(gr))%in%seqnames(Hsapiens)
gr=gr[ok];names(gr)=rownames(x)[ok]
s=SummarizedExperiment(assays=list(counts=x[ok,]),rowRanges=gr)
s=addGCBias(s,genome=Hsapiens)
s=s[is.finite(rowData(s)$bias),]
message("matching ",nrow(s))
m=motifmatchr::matchMotifs(p,s,genome=Hsapiens)
bg=getBackgroundPeaks(s)
saveRDS(bg,"shared_data/background_peaks.rds",compress=FALSE)
mm=motifmatchr::motifMatches(m)
colnames(mm)=map$motif;rownames(mm)=rownames(s)
map$hits=Matrix::colSums(mm)
write.csv(map,"shared_data/motif_annotation.csv",row.names=F)
saveRDS(mm,"shared_data/motif_peak_matches.rds",compress=FALSE)
write.csv(data.frame(cell=colnames(s),depth=Matrix::colSums(assay(s))),"qc/depth.csv",row.names=F)
message("scoring ",Sys.time())
v=computeDeviations(object=s,annotations=m,background_peaks=bg)
z=deviationScores(v);dv=deviations(v)
rownames(z)=rownames(dv)=map$motif
saveRDS(z,"shared_data/all_motif_Zscores.rds",compress=F)
saveRDS(dv,"shared_data/all_motif_deviations.rds",compress=F)
capture.output(sessionInfo(),file="qc/session.txt")
