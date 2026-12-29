# Hearing-associated variants | Prepare the reference and alternate motif evidence for the locus comparison.
suppressPackageStartupMessages({library(data.table);library(motifbreakR);library(BSgenome.Hsapiens.UCSC.hg38)})
setDTthreads(1)
genome38 <- BSgenome.Hsapiens.UCSC.hg38
chr_length <- seqlengths(genome38)
work <- "tmp"
paste_key <- function(...) paste(...,sep=":")
code_root <- Sys.getenv("GWAS_CODE_ROOT")
if (!nzchar(code_root)) stop("Set GWAS_CODE_ROOT to the analysis directory")
source(file.path(code_root, "motif_helpers.R"))
sel=human[motif_tf %in% c("BACH2","SOX2")]
print(as.data.frame(mcols(sel))[,c('geneSymbol','dataSource','providerId')])
h=sel[as.character(mcols(sel)$providerId)%in%c('SOX2_HUMAN','MA1101.1') & as.character(mcols(sel)$dataSource)%in%c('HOCOMOCO','jaspar2018')]
stopifnot(length(h)==2)
for(i in seq_along(h)){
 f=as.character(mcols(h)$geneSymbol[i])
 write.csv(as.matrix(h[[i]]),paste0('data/',toupper(f),'_matrix.csv'))
 print(h[[i]])
}
seq0=as.character(getSeq(genome38,"chr13",start=20222401,end=20223100))
writeLines(seq0,"data/hg38_chr13_20222401_20223100.txt")
links=fread('../batplot/P2G_links.csv')[peak=="chr13:20222500-20222999" & Subtype=="MSDC"]
stopifnot(setequal(links$gene,c('GJB2','GJB6')))
v=unique(links[,.(variant_key=variant)])
v[,c('chr','pos','ref','alt'):=tstrsplit(variant_key,':')]
v[,pos:=as.integer(pos)]
stopifnot(nrow(v)==13,all(substring(seq0,v$pos-20222400,v$pos-20222401+nchar(v$ref))==v$ref))
fwrite(v,'data/variants.csv')
vars=make_granges(v)
fit=motifbreakR(vars,pwmList=h,method="log",filterp=TRUE,threshold=1e-4,show.neutral=TRUE,bkg=c(A=.25,C=.25,G=.25,T=.25),BPPARAM=BiocParallel::SerialParam())
print(fit);print(names(mcols(fit)))
print(as.data.frame(mcols(fit))[,intersect(c('SNP_id','altPos','motifPos','seqMatch','alleleDiff','scoreRef','scoreAlt','pctRef','pctAlt','effect','providerId'),names(mcols(fit)))])
saveRDS(fit,"data/motifbreakR_hits.rds")
writeLines(capture.output(sessionInfo()),'logs/sessionInfo.txt')
