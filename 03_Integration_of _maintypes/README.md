# Cross-platform integration and concordance

[Figure index](../README.md) · [Analysis script](figures_g_h_complete.R)

## Inputs

The script finds the data relative to its own location. Place the following files under a directory named `cochlea_combine` beside the repository root.

| File relative to that directory | Role |
| --- | --- |
| `Edata/multi/all_combine_new.rds` | Multiome RNA profiles |
| `Edata/scRNA/scRNA_combine_filter.rds` | Single-cell RNA profiles |

Both Seurat objects need an RNA assay and `maintype_final` metadata. The workflow starts with annotated objects. Upstream read processing and cell annotation are external.

## Run

Use R with Seurat v5, harmony, ggplot2, patchwork, corrplot and RColorBrewer. From this directory run `Rscript figures_g_h_complete.R`. The script writes both PDFs beside itself. Use a writable copy to preserve previous figures.

## Panel guide

| Panel | Analysis | Output |
| --- | --- | --- |
| S1G | Select 2,000 variable features and integrate with Harmony. Use dimensions 1-30 for the embedding. | `harmony_umap_raster.pdf` |
| S1H | Integrate RNA profiles using anchors and dimensions 1-30. Aggregate scaled expression by platform and cell type, standardize each gene across groups and compute Spearman correlations. | `cor_inter.pdf` |

The correlation panel describes agreement after integration. Group sizes can affect aggregated profiles. The two panels use separate integration steps.
