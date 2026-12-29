# Hearing-associated variants | Evaluate allele-dependent motif scores for P2G-linked variants.
library(data.table)
library(motifbreakR)
library(BSgenome.Hsapiens.UCSC.hg38)
setDTthreads(1)
genome38 <- BSgenome.Hsapiens.UCSC.hg38
chr_length <- seqlengths(genome38)[paste0("chr",c(1:22,"X","Y","M"))]
work <- "tmp"
paste_key <- function(...) paste(..., sep=":")
out <- "results/p2g_motif"
dir.create(out,showWarnings=FALSE)
dir.create("tmp/p2g_by_variant",showWarnings=FALSE)
code_root <- Sys.getenv("GWAS_CODE_ROOT")
if (!nzchar(code_root)) stop("Set GWAS_CODE_ROOT to the analysis directory")
source(file.path(code_root, "motif_helpers.R"))
p <- fread("results/disease_supported/csv/p2g.csv",select=c("variant_key","raw_region","subtype","difference_open"))
p <- unique(p[difference_open==TRUE,.(variant_key,raw_region,subtype)])
stopifnot(uniqueN(p$variant_key)==9515)
v <- unique(p[,.(variant_key)])
v[,c("chr","pos","ref","alt"):=tstrsplit(variant_key,":")]
v[, pos:=as.integer(pos)]
v[,rank_chr:=match(chr,names(chr_length))]
setorder(v,rank_chr,pos)
print(v[, .N,by=.(nr=nchar(ref),na=nchar(alt))][order(-N)][1:12])
v[,status:=fcase(abs(nchar(ref)-nchar(alt))>=50,"long_indel_review", pmin(nchar(ref),nchar(alt))>1,"complex_review",default="scanned")]
print(v[,.N,by=status])
fwrite(v,file.path(out,"variants.csv"))
vars <- make_granges(v[status=="scanned"])
cat("Starting",length(vars),length(human),as.character(packageVersion("motifbreakR")),"\n")
batches <- split(seq_along(vars), ceiling(seq_along(vars)/100))
scan_batch <- function(i){
  dest <- sprintf("tmp/p2g_by_variant/%03d.rds",i)
  if(file.exists(dest)) return(TRUE)
  cat(format(Sys.time()), 'begin',i,'\n')
  fit <- motifbreakR(vars[batches[[i]]],pwmList=human,method="log",filterp=TRUE,threshold=1e-4,
    show.neutral=TRUE,bkg=c(A=.25,C=.25,G=.25,T=.25),BPPARAM=BiocParallel::SerialParam())
  d <- data.table()
  if(length(fit)){
    z <- mcols(fit)
    d <- data.table(variant_key=as.character(z$SNP_id),TF=toupper(as.character(z$geneSymbol)),
      motif_ID=as.character(z$providerId),source=as.character(z$dataSource),start=start(fit),end=end(fit),
      strand=as.character(strand(fit)),score_ref=z$scoreRef,score_alt=z$scoreAlt,
      pct_ref=z$pctRef,pct_alt=z$pctAlt,effect=sub("^neut$","neutral",as.character(z$effect)))
    stopifnot(all(d$variant_key %in% v$variant_key),all(is.finite(d$pct_ref)),all(is.finite(d$pct_alt)))
  }
  saveRDS(d,paste0(dest,".part"))
  stopifnot(file.rename(paste0(dest,".part"),dest))
  cat(format(Sys.time()),i,nrow(d),"\n")
  TRUE
}
scan_safe <- function(i) tryCatch(scan_batch(i),error=function(e){cat('Error',i,conditionMessage(e),'\n');FALSE})
ok <- parallel::mclapply(seq_along(batches),scan_safe,mc.cores=8,mc.preschedule=FALSE)
stopifnot(all(vapply(ok,isTRUE,logical(1))))
cat("SCAN OK\n")
