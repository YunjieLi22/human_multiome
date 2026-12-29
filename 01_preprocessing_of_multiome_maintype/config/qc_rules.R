# Sample-specific conditions from preprocess_multiome.R.
qc_rules <- list(
  pcw11 = quote(
    nCount_ATAC < 15000 & nCount_ATAC >= 1500 &
    nCount_RNA < 30000 & nCount_RNA > 2000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.5 &
    nFeature_RNA < 7000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw11_2a = quote(
    nCount_ATAC < 100000 & nCount_ATAC >= 1000 &
    nCount_RNA < 100000 & nCount_RNA > 1000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.5 &
    nFeature_RNA < 20000 & nFeature_RNA > 500 &
    percent.mt < 15
  ),
  pcw11_2b = quote(
    nCount_ATAC < 100000 & nCount_ATAC >= 1000 &
    nCount_RNA < 75000 & nCount_RNA > 700 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.5 &
    nFeature_RNA < 10000 & nFeature_RNA > 500 &
    percent.mt < 15
  ),
  pcw11_3a = quote(
    nCount_ATAC < 200000 & nCount_ATAC >= 1000 &
    nCount_RNA < 150000 & nCount_RNA > 1000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.5 &
    nFeature_RNA < 15000 & nFeature_RNA > 700 &
    percent.mt < 15
  ),
  pcw11_3b = quote(
    nCount_ATAC < 200000 & nCount_ATAC >= 1000 &
    nCount_RNA < 150000 & nCount_RNA >= 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.5 &
    nFeature_RNA < 15000 & nFeature_RNA >= 1000 &
    percent.mt < 15
  ),
  pcw14 = quote(
    nCount_ATAC < 7500 & nCount_RNA < 30000 &
    nCount_ATAC > 300 & nCount_RNA > 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2 &
    nFeature_RNA < 6000 & nFeature_RNA > 1000 &
    percent.mt < 10
  ),
  pcw14_2 = quote(
    nCount_ATAC < 12000 & nCount_RNA < 20000 &
    nCount_ATAC > 800 & nCount_RNA > 2000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3.0 &
    nFeature_RNA < 5000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw14_3 = quote(
    nCount_ATAC < 12000 & nCount_RNA < 20000 &
    nCount_ATAC > 700 & nCount_RNA > 2000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 2.7 &
    nFeature_RNA < 5000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw14_4a = quote(
    nCount_ATAC < 15000 & nCount_RNA < 15000 &
    nCount_ATAC > 1500 & nCount_RNA > 2500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3.2 &
    nFeature_RNA < 6000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw14_4b = quote(
    nCount_ATAC < 15000 & nCount_RNA < 15000 &
    nCount_ATAC > 1500 & nCount_RNA > 2000 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3.0 &
    nFeature_RNA < 5000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw16 = quote(
    nCount_ATAC < 20000 & nCount_RNA < 20000 &
    nCount_ATAC > 800 & nCount_RNA > 1500 &
    nucleosome_signal < 1.3 & TSS.enrichment > 3 &
    nFeature_RNA < 6000 & nFeature_RNA > 1000 &
    percent.mt < 10
  ),
  pcw16_2a = quote(
    nCount_ATAC < 30000 & nCount_RNA < 30000 &
    nCount_ATAC > 1000 & nCount_RNA > 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3 &
    nFeature_RNA < 6000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw16_2b = quote(
    nCount_ATAC < 30000 & nCount_RNA < 30000 &
    nCount_ATAC > 1000 & nCount_RNA > 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3 &
    nFeature_RNA < 6000 & nFeature_RNA > 1000 &
    percent.mt < 10
  ),
  pcw16_3a = quote(
    nCount_ATAC < 30000 & nCount_RNA < 30000 &
    nCount_ATAC > 1000 & nCount_RNA > 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3 &
    nFeature_RNA < 6000 & nFeature_RNA > 1500 &
    percent.mt < 10
  ),
  pcw16_3b = quote(
    nCount_ATAC < 30000 & nCount_RNA < 30000 &
    nCount_ATAC > 1000 & nCount_RNA > 1500 &
    nucleosome_signal < 1.5 & TSS.enrichment > 3 &
    nFeature_RNA < 6000 & nFeature_RNA > 1000 &
    percent.mt < 10
  ),
  pcw17_1a = quote(
    nCount_ATAC < 25000 & nCount_RNA < 50000 &
    nCount_ATAC > 500 & nCount_RNA > 1500 &
    nucleosome_signal < 2 & TSS.enrichment > 3 &
    nFeature_RNA < 7000 & nFeature_RNA > 1000 &
    percent.mt < 10
  ),
  pcw17_1b = quote(
    nCount_ATAC < 30000 & nCount_RNA < 40000 &
    nCount_ATAC > 500 & nCount_RNA > 1000 &
    nucleosome_signal < 2 & TSS.enrichment > 3 &
    nFeature_RNA < 7500 & nFeature_RNA > 700 &
    percent.mt < 10
  ),
  pcw17_2a = quote(
    nFeature_RNA >= 500 & nFeature_RNA <= 10000 &
    nCount_RNA >= 600 & nCount_RNA <= 60000 &
    nCount_ATAC >= 800 & nCount_ATAC <= 50000 &
    TSS.enrichment >= 4 & nucleosome_signal < 2 &
    percent.mt < 10
  ),
  pcw17_2b = quote(
    nFeature_RNA >= 500 & nFeature_RNA <= 10000 &
    nCount_RNA >= 600 & nCount_RNA <= 60000 &
    nCount_ATAC >= 800 & nCount_ATAC <= 50000 &
    TSS.enrichment >= 4 & nucleosome_signal < 2 &
    percent.mt < 10
  )
)
