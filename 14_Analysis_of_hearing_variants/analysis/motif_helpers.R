# Hearing-associated variants | Share motif resources and genomic variant conversion across scanning steps.
# Human motif matrices and variant ranges shared by motif analyses.
data("hocomoco", package = "motifbreakR", envir = environment())
# The bundled HOCOMOCO object was serialized with an older MotifList class.
hocomoco <- MotifDb:::MotifList(as.list(hocomoco), as.data.frame(mcols(hocomoco)))
motifs <- MotifDb::MotifDb
is_human <- function(m) grepl("^hsapiens-|_human", names(m), ignore.case = TRUE) |
  grepl("homo.?sapiens|^human$", as.character(mcols(m)$organism), ignore.case = TRUE)
human <- c(hocomoco[is_human(hocomoco)], motifs[is_human(motifs) & grepl("jaspar", as.character(mcols(motifs)$dataSource), ignore.case = TRUE)])
human <- human[!duplicated(paste(mcols(human)$dataSource, mcols(human)$providerId))]
motif_tf <- toupper(as.character(mcols(human)$geneSymbol))
stopifnot(length(human) > 0L, length(motif_tf) == length(human), any(!is.na(motif_tf) & nzchar(motif_tf)))

make_granges <- function(d) {
  d <- copy(d)
  vcf <- tempfile(tmpdir = work, fileext = ".vcf")
  compressed <- paste0(vcf, ".gz")
  on.exit(unlink(c(vcf, compressed, paste0(compressed, ".tbi"))))
  writeLines(c("##fileformat=VCFv4.2", sprintf("##contig=<ID=%s,length=%s>", names(chr_length), chr_length),
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), vcf)
  if ("rank_chr" %in% names(d)) setorder(d, rank_chr, pos, ref, alt) else setorder(d, pos, ref, alt)
  fwrite(d[, .(chr, pos, variant_key, ref, alt, qual = ".", filter = "PASS", info = ".")],
         vcf, sep = "\t", append = TRUE, quote = FALSE)
  Rsamtools::bgzip(vcf, dest = compressed)
  Rsamtools::indexTabix(compressed, format = "vcf")
  z <- snps.from.file(compressed, search.genome = genome38, format = "vcf", indels = TRUE)
  z$SNP_id <- paste_key(as.character(seqnames(z)), start(z), as.character(z$REF), as.character(z$ALT))
  stopifnot(length(z) == nrow(d), setequal(z$SNP_id, d$variant_key))
  z
}

