# Hearing-associated variants | Evaluate motif score significance for the representative allele comparisons.
suppressPackageStartupMessages({library(motifbreakR)})
f=readRDS("data/motifbreakR_hits.rds")
for (x in names(attr(f,"scoremotifs"))){
 m=attr(f,"scoremotifs")[[x]]
 print(x)
 write.csv(m[c('A','C','G','T'),],paste0('data/',ifelse(grepl('SOX2',x),'SOX2','BACH2'),'_log.csv'))
}
# Use a uniform nucleotide background for the motif score null distribution.
p=calculatePvalue(f,background=c(A=.25,C=.25,G=.25,T=.25))
df=as.data.frame(mcols(p))
df$strand=as.character(strand(p))
df$offsets=sapply(df$motifPos,paste,collapse=':')
write.csv(df[,c('SNP_id','geneSymbol','providerId','dataSource','strand','offsets','seqMatch','scoreRef','scoreAlt','pctRef','pctAlt','Refpvalue','Altpvalue','effect')],"data/hits.csv",row.names=FALSE)
