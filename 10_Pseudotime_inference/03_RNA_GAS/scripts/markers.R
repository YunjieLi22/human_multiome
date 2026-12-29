# Hair cell pseudotime | Rank stage markers with detectable gene activity for paired heatmaps.
expression_activity <- function(counts, activity, lineage) {
  cells <- rownames(lineage)
  expression <- CreateSeuratObject(counts = counts[, cells, drop = FALSE], assay = "RNA")
  stopifnot(identical(Cells(expression), cells))
  expression <- Seurat::NormalizeData(expression, normalization.method = "LogNormalize",
    scale.factor = 10000, verbose = FALSE)
  Idents(expression) <- lineage$stage
  markers <- Seurat::FindAllMarkers(expression, assay = "RNA", slot = "data", test.use = "wilcox",
    only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, return.thresh = Inf, verbose = FALSE)
  required <- c("gene", "cluster", "avg_log2FC", "p_val_adj")
  if (!all(required %in% names(markers))) stop("No marker test results for ", paste(levels(lineage$stage), collapse = "/"))
  markers$stage <- factor(as.character(markers$cluster), levels = levels(lineage$stage))
  markers <- markers[order(markers$stage, -markers$avg_log2FC, markers$gene), ]
  markers$exclusion <- ifelse(is.finite(markers$p_val_adj) & markers$p_val_adj < 0.05 &
    is.finite(markers$avg_log2FC) & markers$pct.1 >= .1 & markers$avg_log2FC >= 0.25, "", "marker_threshold")
  rna <- LayerData(expression, layer = "data")
  detected <- Matrix::rowSums(activity[, cells, drop = FALSE] > 0) > 0
  unavailable <- markers$exclusion == "" & !markers$gene %in% names(detected)[detected]
  markers$exclusion[unavailable] <- "no_detectable_GAS_peaks"
  eligible <- which(markers$exclusion == "")
  # Assign genes shared by several stages to their strongest expression contrast.
  ranked <- eligible[order(-markers$avg_log2FC[eligible], markers$p_val_adj[eligible],markers$stage[eligible],
    markers$gene[eligible], method = "radix")]
  markers$exclusion[ranked[duplicated(markers$gene[ranked])]] <- "assigned_to_higher_fold_change_stage"
  for(st in levels(lineage$stage)){ix=ranked[markers$stage[ranked]==st & markers$exclusion[ranked]==""];markers$exclusion[ix[-seq_len(200)]]="outside_top200"}
  selected <- markers[markers$exclusion == "", ]
  if (!nrow(selected)) stop("No detectable marker genes")
 list(all=markers,top=selected)
}
library(Seurat)
g=readRDS("shared_data/gene_activity_normalized.rds")
for(l in c("IHC","OHC")){
 p=file.path("shared_data",l)
 d=read.csv(file.path(p,"cells.csv"));rownames(d)=d$cell_barcode
 o=readRDS(file.path("01_CCA",l,paste0(l,"_CCA.rds")))
 d$stage=factor(d$stage,levels=levels(o$newtype_final))
 a=expression_activity(LayerData(o,assay="RNA",layer="counts"),g,d)
 write.csv(a$all,file.path(p,"RNA_markers_all.csv"),row.names=F)
 write.csv(a$top,file.path(p,"RNA_markers_selected.csv"),row.names=F)
}
