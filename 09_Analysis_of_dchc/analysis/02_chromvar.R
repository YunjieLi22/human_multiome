source("common.R")
library(JASPAR2022)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomeInfoDb)
library(GenomicRanges)
library(chromVAR)
library(BiocParallel)

x <- load_final()
DefaultAssay(x) <- "ATAC"
pfm <- getMatrixSet(JASPAR2022, opts = list(collection = "CORE",
                                          tax_group = "vertebrates", all_versions = FALSE))
genome <- BSgenome.Hsapiens.UCSC.hg38
valid <- as.character(seqnames(granges(x[["ATAC"]]))) %in% seqlevels(genome)
stopifnot(any(valid))
x[["peaks"]] <- subset(x[["ATAC"]], features = rownames(x[["ATAC"]])[valid])
DefaultAssay(x) <- "peaks"
x <- AddMotifs(x, genome = genome, pfm = pfm)
x <- RegionStats(x, genome = genome)
future::plan(future::sequential)
register(SerialParam())
x <- RunChromVAR(x, genome = genome, assay = "peaks")
lookup <- data.frame(motif_name = names(pfm),
                     gene_name = vapply(pfm, TFBSTools::name, character(1)))
write.csv(lookup, "results/motif_data_all.csv", row.names = FALSE)
saveRDS(x, "results/dchc_chromvar.rds")
