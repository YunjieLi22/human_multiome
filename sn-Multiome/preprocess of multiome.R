
################## preprocess of multiomics ################

library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(tidydr)
library(EnhancedVolcano)
library(scCustomize)
library(harmony)

library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)

#data loading
counts_11 = Read10X_h5("E:/human multiome/dataset/multiome/PCW11_matrix.h5")
fragpath_11 <- "E:/human multiome/dataset/multiome/E11atac_fragments.tsv.gz"

counts_11_2a = Read10X_h5("E:/human multiome/dataset/multiome/E11_2_1filtered_feature_bc_matrix.h5")
fragpath_11_2a <- "E:/human multiome/dataset/multiome/E11_2_1atac_fragments.tsv.gz"
counts_11_2b = Read10X_h5("E:/human multiome/dataset/multiome/E11_2_2filtered_feature_bc_matrix.h5")
fragpath_11_2b <- "E:/human multiome/dataset/multiome/E11_2_2atac_fragments.tsv.gz"

counts_11_3a = Read10X_h5("E:/human multiome/dataset/multiome/E11_3_1filtered_feature_bc_matrix.h5")
fragpath_11_3a <- "E:/human multiome/dataset/multiome/E11_3_1atac_fragments.tsv.gz"
counts_11_3b = Read10X_h5("E:/human multiome/dataset/multiome/E11_3_2filtered_feature_bc_matrix.h5")
fragpath_11_3b <- "E:/human multiome/dataset/multiome/E11_3_2atac_fragments.tsv.gz"

counts_14 = Read10X_h5("E:/human multiome/dataset/multiome/PCW14_matrix.h5")
fragpath_14 <- "E:/human multiome/dataset/multiome/E14atac_fragments.tsv.gz"

counts_14_2 = Read10X_h5("E:/human multiome/dataset/multiome/E14_2filtered_feature_bc_matrix.h5")
fragpath_14_2 <- "E:/human multiome/dataset/multiome/E14_2atac_fragments.tsv.gz"

counts_14_3 = Read10X_h5("E:/human multiome/dataset/multiome/E14_3filtered_feature_bc_matrix.h5")
fragpath_14_3 <- "E:/human multiome/dataset/multiome/E14_3atac_fragments.tsv.gz"


counts_14_4a = Read10X_h5("E:/human multiome/dataset/multiome/E14_4_1filtered_feature_bc_matrix.h5")
counts_14_4b = Read10X_h5("E:/human multiome/dataset/multiome/E14_4_2filtered_feature_bc_matrix.h5")
fragpath_14_4a <- "E:/human multiome/dataset/multiome/E14_4_1atac_fragments.tsv.gz"
fragpath_14_4b <- "E:/human multiome/dataset/multiome/E14_4_2atac_fragments.tsv.gz"


counts_16 = Read10X_h5("E:/human multiome/dataset/multiome/PCW16_matrix.h5")
fragpath_16 <- "E:/human multiome/dataset/multiome/E16atac_fragments.tsv.gz"

counts_16_2a = Read10X_h5("E:/human multiome/dataset/multiome/E16_2_1filtered_feature_bc_matrix.h5")
fragpath_16_2a <- "E:/human multiome/dataset/multiome/E16_2_1atac_fragments.tsv.gz"
counts_16_2b = Read10X_h5("E:/human multiome/dataset/multiome/E16_2_2filtered_feature_bc_matrix.h5")
fragpath_16_2b <- "E:/human multiome/dataset/multiome/E16_2_2atac_fragments.tsv.gz"


counts_16_3a = Read10X_h5("E:/human multiome/dataset/multiome/E16_3_1filtered_feature_bc_matrix.h5")
fragpath_16_3a <- "E:/human multiome/dataset/multiome/E16_3_1atac_fragments.tsv.gz"
counts_16_3b = Read10X_h5("E:/human multiome/dataset/multiome/E16_3_2filtered_feature_bc_matrix.h5")
fragpath_16_3b <- "E:/human multiome/dataset/multiome/E16_3_2atac_fragments.tsv.gz"


counts_17_1a =  Read10X_h5("E:/human multiome/dataset/multiome/E17_1_1filtered_feature_bc_matrix.h5")
fragpath_17_1a = "E:/human multiome/dataset/multiome/E17_1_1atac_fragments.tsv.gz"
counts_17_1b =  Read10X_h5("E:/human multiome/dataset/multiome/E17_1_2filtered_feature_bc_matrix.h5")
fragpath_17_1b = "E:/human multiome/dataset/multiome/E17_1_2atac_fragments.tsv.gz"

counts_17_2a =  Read10X_h5("E:/human multiome/dataset/multiome/E17_2_1filtered_feature_bc_matrix.h5")
fragpath_17_2a = "E:/human multiome/dataset/multiome/E17_2a_atac_fragments.tsv.gz"
counts_17_2b =  Read10X_h5("E:/human multiome/dataset/multiome/E17_2_2filtered_feature_bc_matrix.h5")
fragpath_17_2b = "E:/human multiome/dataset/multiome/E17_2b_atac_fragments.tsv.gz"




annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0('chr', seqlevels(annotation))

#object creation
#object creation
pcw_11 <- CreateSeuratObject(
  counts = counts_11$`Gene Expression`,
  assay = "RNA"
)
pcw_11[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_11$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_11,
  annotation = annotation
)

pcw_11_2a <- CreateSeuratObject(
  counts = counts_11_2a$`Gene Expression`,
  assay = "RNA"
)
pcw_11_2a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_11_2a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_11_2a,
  annotation = annotation
)
pcw_11_2b <- CreateSeuratObject(
  counts = counts_11_2b$`Gene Expression`,
  assay = "RNA"
)
pcw_11_2b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_11_2b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_11_2b,
  annotation = annotation
)

pcw_11_3a <- CreateSeuratObject(
  counts = counts_11_3a$`Gene Expression`,
  assay = "RNA"
)
pcw_11_3a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_11_3a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_11_3a,
  annotation = annotation
)
pcw_11_3b <- CreateSeuratObject(
  counts = counts_11_3b$`Gene Expression`,
  assay = "RNA"
)
pcw_11_3b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_11_3b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_11_3b,
  annotation = annotation
)


pcw_14 <- CreateSeuratObject(
  counts = counts_14$`Gene Expression`,
  assay = "RNA"
)
pcw_14[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_14$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_14,
  annotation = annotation
)

##PCW14_bu
pcw_14_2 <- CreateSeuratObject(
  counts = counts_14_2$`Gene Expression`,
  assay = "RNA"
)
pcw_14_2[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_14_2$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_14_2,
  annotation = annotation
)

pcw_14_3 <- CreateSeuratObject(
  counts = counts_14_3$`Gene Expression`,
  assay = "RNA"
)
pcw_14_3[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_14_3$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_14_3,
  annotation = annotation
)

pcw_14_4a <- CreateSeuratObject(
  counts = counts_14_4a$`Gene Expression`,
  assay = "RNA"
)
pcw_14_4a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_14_4a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_14_4a,
  annotation = annotation
)

pcw_14_4b <- CreateSeuratObject(
  counts = counts_14_4b$`Gene Expression`,
  assay = "RNA"
)
pcw_14_4b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_14_4b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_14_4b,
  annotation = annotation
)


pcw_16 <- CreateSeuratObject(
  counts = counts_16$`Gene Expression`,
  assay = "RNA"
)
pcw_16[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_16$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_16,
  annotation = annotation
)

pcw_16_2a <- CreateSeuratObject(
  counts = counts_16_2a$`Gene Expression`,
  assay = "RNA"
)
pcw_16_2a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_16_2a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_16_2a,
  annotation = annotation
)
pcw_16_2b <- CreateSeuratObject(
  counts = counts_16_2b$`Gene Expression`,
  assay = "RNA"
)
pcw_16_2b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_16_2b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_16_2b,
  annotation = annotation
)

pcw_16_3a <- CreateSeuratObject(
  counts = counts_16_3a$`Gene Expression`,
  assay = "RNA"
)
pcw_16_3a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_16_3a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_16_3a,
  annotation = annotation
)
pcw_16_3b <- CreateSeuratObject(
  counts = counts_16_3b$`Gene Expression`,
  assay = "RNA"
)
pcw_16_3b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_16_3b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_16_3b,
  annotation = annotation
)


pcw_17_1a <- CreateSeuratObject(
  counts = counts_17_1a$`Gene Expression`,
  assay = "RNA"
)
pcw_17_1a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_17_1a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_17_1a,
  annotation = annotation
)

pcw_17_1b <- CreateSeuratObject(
  counts = counts_17_1b$`Gene Expression`,
  assay = "RNA"
)
pcw_17_1b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_17_1b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_17_1b,
  annotation = annotation
)

pcw_17_2a <- CreateSeuratObject(
  counts = counts_17_2a$`Gene Expression`,
  assay = "RNA"
)
pcw_17_2a[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_17_2a$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_17_2a,
  annotation = annotation
)

pcw_17_2b <- CreateSeuratObject(
  counts = counts_17_2b$`Gene Expression`,
  assay = "RNA"
)
pcw_17_2b[["ATAC"]] <- CreateChromatinAssay(
  counts = counts_17_2b$Peaks,
  sep = c(":", "-"),
  fragments = fragpath_17_2b,
  annotation = annotation
)

#Quality control

runATAC_QC <- function(obj) {
  DefaultAssay(obj) <- "ATAC"
  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj)
  return(obj)
}

pcw_11 = runATAC_QC(pcw_11)
pcw_11_2a = runATAC_QC(pcw_11_2a)
pcw_11_2b = runATAC_QC(pcw_11_2b)
pcw_11_3a = runATAC_QC(pcw_11_3a)
pcw_11_3b = runATAC_QC(pcw_11_3b)

pcw_14 = runATAC_QC(pcw_14)
pcw_14_2 = runATAC_QC(pcw_14_2)
pcw_14_3 = runATAC_QC(pcw_14_3)
pcw_14_4a = runATAC_QC(pcw_14_4a)
pcw_14_4b = runATAC_QC(pcw_14_4b)

pcw_16 = runATAC_QC(pcw_16)
pcw_16_2a = runATAC_QC(pcw_16_2a)
pcw_16_2b = runATAC_QC(pcw_16_2b)
pcw_16_3a = runATAC_QC(pcw_16_3a)
pcw_16_3b = runATAC_QC(pcw_16_3b)

pcw_17_1a = runATAC_QC(pcw_17_1a)
pcw_17_1b = runATAC_QC(pcw_17_1b)
pcw_17_2a = runATAC_QC(pcw_17_2a)
pcw_17_2b = runATAC_QC(pcw_17_2b)

DensityScatter(pcw_11, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_11, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)

DensityScatter(pcw_14, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_14_2, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_14_3, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_14_4a, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_14_4b, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)

DensityScatter(pcw_16, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_16_2a, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_16_2b, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_16_3a, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_16_3b, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)

DensityScatter(pcw_17_1a, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_17_1b, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)

DensityScatter(pcw_17_2a, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(pcw_17_2b, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)


#Quality control filtering

pcw_11[['percent.mt']] <- PercentageFeatureSet(pcw_11, pattern = "^MT-")
pcw_11 <- subset(
  x = pcw_11,
  subset = nCount_ATAC < 15000 &
    nCount_ATAC >= 1500 &
    nCount_RNA < 30000 &
    nCount_RNA > 2000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.5 &
    nFeature_RNA < 7000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_11_2a[['percent.mt']] <- PercentageFeatureSet(pcw_11_2a, pattern = "^MT-")
pcw_11_2a <- subset(
  x = pcw_11_2a,
  subset = nCount_ATAC < 100000 &
    nCount_ATAC >= 1000 &
    nCount_RNA < 100000 &
    nCount_RNA > 1000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.5 &
    nFeature_RNA < 20000 &
    nFeature_RNA > 500 &
    percent.mt < 15
)


pcw_11_2b[['percent.mt']] <- PercentageFeatureSet(pcw_11_2b, pattern = "^MT-")
pcw_11_2b <- subset(
  x = pcw_11_2b,
  subset = nCount_ATAC < 100000 &
    nCount_ATAC >= 1000 &
    nCount_RNA < 75000 &
    nCount_RNA > 700 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.5 &
    nFeature_RNA < 10000 &
    nFeature_RNA > 500 &
    percent.mt < 15
)


pcw_11_3a[['percent.mt']] <- PercentageFeatureSet(pcw_11_3a, pattern = "^MT-")
pcw_11_3a <- subset(
  x = pcw_11_3a,
  subset = nCount_ATAC < 200000 &
    nCount_ATAC >= 1000 &
    nCount_RNA < 150000 &
    nCount_RNA > 1000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.5 &
    nFeature_RNA < 15000 &
    nFeature_RNA > 700 &
    percent.mt < 15
)


pcw_11_3b[['percent.mt']] <- PercentageFeatureSet(pcw_11_3b, pattern = "^MT-")
pcw_11_3b <- subset(
  x = pcw_11_3b,
  subset = nCount_ATAC < 200000 &
    nCount_ATAC >= 1000 &
    nCount_RNA < 150000 &
    nCount_RNA >= 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.5 &
    nFeature_RNA < 15000 &
    nFeature_RNA >= 1000 &
    percent.mt < 15
)


#PCW14

pcw_14 <- subset(
  x = pcw_14,
  subset = nCount_ATAC < 7500 &
    nCount_RNA < 30000 &
    nCount_ATAC > 300 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2
)
pcw_14[['percent.mt']] <- PercentageFeatureSet(pcw_14, pattern = "^MT-")
pcw_14 <- subset(
  x = pcw_14,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1000 &
    percent.mt < 10
)


pcw_14_2 <- subset(
  x = pcw_14_2,
  subset = nCount_ATAC < 12000 &
    nCount_RNA < 20000 &
    nCount_ATAC > 800 &
    nCount_RNA > 2000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3.0
)
pcw_14_2[['percent.mt']] <- PercentageFeatureSet(pcw_14_2, pattern = "^MT-")
pcw_14_2 <- subset(
  x = pcw_14_2,
  subset = 
    nFeature_RNA < 5000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_14_3 <- subset(
  x = pcw_14_3,
  subset = nCount_ATAC < 12000 &
    nCount_RNA < 20000 &
    nCount_ATAC > 700 &
    nCount_RNA > 2000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 2.7
)
DefaultAssay(pcw_14_3) = "RNA"
pcw_14_3[['percent.mt']] <- PercentageFeatureSet(pcw_14_3, pattern = "^MT-")
pcw_14_3 <- subset(
  x = pcw_14_3,
  subset = 
    nFeature_RNA < 5000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_14_4a <- subset(
  x = pcw_14_4a,
  subset = nCount_ATAC < 15000 &
    nCount_RNA < 15000 &
    nCount_ATAC > 1500 &
    nCount_RNA > 2500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3.2
)
DefaultAssay(pcw_14_4a) = "RNA"
pcw_14_4a[['percent.mt']] <- PercentageFeatureSet(pcw_14_4a, pattern = "^MT-")
pcw_14_4a <- subset(
  x = pcw_14_4a,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_14_4b <- subset(
  x = pcw_14_4b,
  subset = nCount_ATAC < 15000 &
    nCount_RNA < 15000 &
    nCount_ATAC > 1500 &
    nCount_RNA > 2000 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3.0
)
pcw_14_4b[['percent.mt']] <- PercentageFeatureSet(pcw_14_4b, pattern = "^MT-")
pcw_14_4b <- subset(
  x = pcw_14_4b,
  subset = 
    nFeature_RNA < 5000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


#PCW16

pcw_16 <- subset(
  x = pcw_16,
  subset = nCount_ATAC < 20000 &
    nCount_RNA < 20000 &
    nCount_ATAC > 800 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.3 &
    TSS.enrichment > 3
)
pcw_16[['percent.mt']] <- PercentageFeatureSet(pcw_16, pattern = "^MT-")
pcw_16 <- subset(
  x = pcw_16,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1000 &
    percent.mt < 10
)


pcw_16_2a <- subset(
  x = pcw_16_2a,
  subset = nCount_ATAC < 30000 &
    nCount_RNA < 30000 &
    nCount_ATAC > 1000 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3
)
pcw_16_2a[['percent.mt']] <- PercentageFeatureSet(pcw_16_2a, pattern = "^MT-")
pcw_16_2a <- subset(
  x = pcw_16_2a,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_16_2b <- subset(
  x = pcw_16_2b,
  subset = nCount_ATAC < 30000 &
    nCount_RNA < 30000 &
    nCount_ATAC > 1000 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3
)
pcw_16_2b[['percent.mt']] <- PercentageFeatureSet(pcw_16_2b, pattern = "^MT-")
pcw_16_2b <- subset(
  x = pcw_16_2b,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1000 &
    percent.mt < 10
)


pcw_16_3a <- subset(
  x = pcw_16_3a,
  subset = nCount_ATAC < 30000 &
    nCount_RNA < 30000 &
    nCount_ATAC > 1000 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3
)
pcw_16_3a[['percent.mt']] <- PercentageFeatureSet(pcw_16_3a, pattern = "^MT-")
pcw_16_3a <- subset(
  x = pcw_16_3a,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1500 &
    percent.mt < 10
)


pcw_16_3b <- subset(
  x = pcw_16_3b,
  subset = nCount_ATAC < 30000 &
    nCount_RNA < 30000 &
    nCount_ATAC > 1000 &
    nCount_RNA > 1500 &
    nucleosome_signal < 1.5 &
    TSS.enrichment > 3
)
pcw_16_3b[['percent.mt']] <- PercentageFeatureSet(pcw_16_3b, pattern = "^MT-")
pcw_16_3b <- subset(
  x = pcw_16_3b,
  subset = 
    nFeature_RNA < 6000 &
    nFeature_RNA > 1000 &
    percent.mt < 10
)


#PCW17

pcw_17_1a <- subset(
  x = pcw_17_1a,
  subset = nCount_ATAC < 25000 &
    nCount_RNA < 50000 &
    nCount_ATAC > 500 &
    nCount_RNA > 1500 &
    nucleosome_signal < 2 &
    TSS.enrichment > 3
)
pcw_17_1a[['percent.mt']] <- PercentageFeatureSet(pcw_17_1a, pattern = "^MT-")
pcw_17_1a <- subset(
  x = pcw_17_1a,
  subset = 
    nFeature_RNA < 7000 &
    nFeature_RNA > 1000 &
    percent.mt < 10
)


pcw_17_1b <- subset(
  x = pcw_17_1b,
  subset = nCount_ATAC < 30000 &
    nCount_RNA < 40000 &
    nCount_ATAC > 500 &
    nCount_RNA > 1000 &
    nucleosome_signal < 2 &
    TSS.enrichment > 3
)
pcw_17_1b[['percent.mt']] <- PercentageFeatureSet(pcw_17_1b, pattern = "^MT-")
pcw_17_1b <- subset(
  x = pcw_17_1b,
  subset = 
    nFeature_RNA < 7500 &
    nFeature_RNA > 700 &
    percent.mt < 10
)


pcw_17_2a[['percent.mt']] <- PercentageFeatureSet(pcw_17_2a, pattern = "^MT-")
pcw_17_2a <- subset(
  pcw_17_2a,
  subset =
    nFeature_RNA >= 500 &
    nFeature_RNA <= 10000 &
    nCount_RNA >= 600 &
    nCount_RNA <= 60000 &
    nCount_ATAC >= 800 &
    nCount_ATAC <= 50000 &
    TSS.enrichment >= 4 & 
    nucleosome_signal < 2 &
    percent.mt < 10
)


pcw_17_2b[['percent.mt']] <- PercentageFeatureSet(pcw_17_2b, pattern = "^MT-")
pcw_17_2b <- subset(
  x = pcw_17_2b,
  subset = 
    nFeature_RNA >= 500 &
    nFeature_RNA <= 10000 &
    nCount_RNA >= 600 &
    nCount_RNA <= 60000 &
    nCount_ATAC >= 800 &
    nCount_ATAC <= 50000 &
    TSS.enrichment >= 4 &
    nucleosome_signal < 2 &
    percent.mt < 10
)

#combine pcw11
pcw_11_2 = merge(
  x = pcw_11_2a,
  y = pcw_11_2b
)
pcw_11_2[["RNA"]] <- JoinLayers(pcw_11_2[["RNA"]])

pcw_11_3 = merge(
  x = pcw_11_3a,
  y = pcw_11_3b
)
pcw_11_3[["RNA"]] <- JoinLayers(pcw_11_3[["RNA"]])

pcw_11$batch = "pcw11"
pcw_11_2$batch = "pcw11_2"
pcw_11_3$batch = "pcw11_3"

pcw_list <- list(pcw_11, pcw_11_2, pcw_11_3)


#combine pcw14
pcw_14_4 = merge(
  x = pcw_14_4a,
  y = pcw_14_4b
)
pcw_14_4[["RNA"]] <- JoinLayers(pcw_14_4[["RNA"]])

pcw_list <- list(pcw_14, pcw_14_2, pcw_14_3, pcw_14_4)


#combine pcw16
pcw_16_2 = merge(
  x = pcw_16_2a,
  y = pcw_16_2b
)

pcw_16_3 = merge(
  x = pcw_16_3a,
  y = pcw_16_3b
)

pcw_16_2$batch = "pcw16_2"
pcw_16_3$batch = "pcw16_3"

pcw_list <- list(pcw_16, pcw_16_2, pcw_16_3)


#combine pcw17
pcw_17_1 = merge(
  x = pcw_17_1a,
  y = pcw_17_1b
)

pcw_17_2 = merge(
  x = pcw_17_2a,
  y = pcw_17_2b
)

pcw_17_1$batch = "pcw17_1"
pcw_17_2$batch = "pcw17_2"

pcw_list <- list(pcw_17_1, pcw_17_2)

#perform combination
#perform combination
pcw_list <- lapply(pcw_list, function(obj){
  
  DefaultAssay(obj) <- "RNA"
  
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 50)
  
  DefaultAssay(obj) <- "ATAC"
  
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj)
  obj <- RunSVD(obj, n = 50)
  
  return(obj)
})

pcw_integrated <- merge(
  x = pcw_list[[1]],
  y = pcw_list[-1],
  project = "multiome"
)


DefaultAssay(pcw_integrated) <- "RNA"
pcw_integrated <- JoinLayers(pcw_integrated) 

pcw_integrated <- NormalizeData(pcw_integrated)
pcw_integrated <- FindVariableFeatures(pcw_integrated)
pcw_integrated <- ScaleData(pcw_integrated)
pcw_integrated <- RunPCA(pcw_integrated, npcs = 50)

pcw_integrated <- harmony::RunHarmony(
  pcw_integrated,
  group.by.vars = "batch",
  reduction.vars = "pca"
)

DefaultAssay(pcw_integrated) <- "ATAC"

pcw_integrated <- RunTFIDF(pcw_integrated)
pcw_integrated <- FindTopFeatures(pcw_integrated)
pcw_integrated <- RunSVD(pcw_integrated, n = 50)

lsi_embed <- Embeddings(pcw_integrated, "lsi")
harmony_embed <- HarmonyMatrix(
  data_mat = lsi_embed,
  meta_data = pcw_integrated@meta.data,
  vars_use = "batch"
)

pcw_integrated[["harmony.lsi"]] <- CreateDimReducObject(
  embeddings = harmony_embed,
  key = "harmony_",
  assay = "ATAC"
)

pcw_integrated <- FindMultiModalNeighbors(
  object = pcw_integrated,
  reduction.list = list("harmony", "harmony.lsi"),
  dims.list = list(1:40, 2:40)
)

pcw_integrated <- RunUMAP(
  pcw_integrated,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap"
)


pcw_integrated = pcw_11 #pcw_14, pcw_16, pcw_17














