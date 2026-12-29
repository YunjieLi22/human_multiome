# Optional motif deviation analysis from the merged multiome workflow.
motif_deviations <- function(all_combine) {
  DefaultAssay(all_combine) <- "ATAC"
  pfm <- TFBSTools::getMatrixSet(
    JASPAR2022, opts = list(collection = "CORE", tax_group = "vertebrates",
                            all_versions = FALSE)
  )
  genome <- BSgenome.Hsapiens.UCSC.hg38
  peaks <- granges(all_combine[["ATAC"]])
  valid <- as.character(seqnames(peaks)) %in% seqlevels(genome)
  keep <- rownames(all_combine[["ATAC"]])[valid]
  all_combine[["ATAC"]] <- subset(all_combine[["ATAC"]], features = keep)
  all_combine <- AddMotifs(all_combine, genome = genome, pfm = pfm)
  all_combine <- RegionStats(all_combine, genome = genome)
  old_plan <- future::plan("sequential")
  on.exit(future::plan(old_plan))
  old_param <- BiocParallel::bpparam()
  BiocParallel::register(BiocParallel::SerialParam())
  on.exit(BiocParallel::register(old_param), add = TRUE)
  RunChromVAR(all_combine, genome = genome, assay = "ATAC")
}
