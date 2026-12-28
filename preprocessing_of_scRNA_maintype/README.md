# Single-cell RNA sequencing analysis of the developing human cochlea

## Figure guide

[Figure index](../README.md) · [Analysis](#contents) · [Plot from a merged object](#plot-from-a-merged-object) · [Source guide](SOURCE_MAP.tsv)

| Panels | Workflow | Products |
| --- | --- | --- |
| 1C | [Plot main cell types](figures/1C/plot_umap.R) on the pooled Harmony embedding | scRNA-seq UMAP |
| S1B | [Summarize marker expression](figures/S1B/plot_markers.R) by main cell type | Dot heatmap of scaled mean expression and the fraction of cells expressing each gene |
| S1D | [Calculate cell-type proportions](figures/S1D/plot_proportions.R) within each sample | Stacked percentage bars for the 12 scRNA-seq samples |

## Contents

| Script | Analysis |
| --- | --- |
| [01_preprocess.R](analysis/01_preprocess.R) | Load the 10x H5 files, apply sample-specific filters, normalize counts and select variable genes. |
| [02_integrate.R](analysis/02_integrate.R) | Integrate the four samples in each age group and run PCA, clustering and UMAP. |
| [03_transfer_labels.R](analysis/03_transfer_labels.R) | Transfer main cell-type labels from the corresponding multiome reference with Seurat. |
| [04_merge.R](analysis/04_merge.R) | Integrate the three age groups, correct for sample with Harmony and compute the pooled UMAP. |

The [sample table](config/samples.tsv) contains the original filenames,
project IDs and QC cutoffs. The [shared plotting settings](figures/common.R)
define the order and colors of the 11 main cell types.

## Working directory

Run R from `Analysis_of_scRNA/`. Paths below are relative to that directory.
The input matrices, reference objects, marker list and merged object are
external data files.

### Plot from a merged object

Use Seurat, ggplot2, tidydr, scales, ComplexHeatmap, circlize, tidyr
and tidyselect. Each plot can be run independently. Set `type_col` to
the reviewed cell-type field if your saved object uses a different name.

```r
library(Seurat)
library(ggplot2)
scRNA <- readRDS("dataset/sc/scRNA_combine.rds")

source("figures/1C/plot_umap.R")
plot_1C(scRNA)

source("figures/S1D/plot_proportions.R")
props <- plot_S1D(scRNA)
write.csv(props, "results/S1D_proportions.csv", row.names = FALSE)

source("figures/S1B/plot_markers.R")
markers <- read.csv("data/markers_representative.csv")$genes
DefaultAssay(scRNA) <- "RNA"
plot_S1B(scRNA, markers)
```

**Figure 1C.** The plot uses `harmony.umap` and reports the cell count
from the object. The source uses a legend. The manuscript's manual text
placements are separate from the UMAP code.

**Figure S1B.** The plotting source expects an existing `markers` vector
and uses the active assay. The example uses normalized RNA and the
`genes` column from the marker table used in Figure 1D. Confirm the
marker list and active assay for the scRNA-seq panel. The script reverses
the gene rows, disables clustering and maps `avg.exp.scaled` to color
and `pct.exp / 100` to circle radius. The maximum radius is 2.8 mm.

**Figure S1D.** The original proportion block groups the multiome object
by age. This version applies the same stacked percentage calculation to
scRNA-seq cells by `orig.ident`. Each sample sums to 100%. For saved
objects with curated sample names, use `sample_col = "sample"`. Supply
`sample_order` and `labels` to set the ID order and corresponding printed
labels. The project IDs alone do not identify the exact PCW and replicate
labels shown in the manuscript.

### Run from raw counts

Use Seurat v5, hdf5r, harmony and Signac for multiome reference objects.
Each reference needs an RNA PCA reduction named `pca` and the indicated
metadata column. Check the reference assay and label fields before mapping.

| Group | Multiome reference | Label field | Transfer dimensions |
| --- | --- | --- | --- |
| pcw11 | `pcw11_combine.rds` | `maintype` | 1–30 |
| pcw14 | `pcw14_combine.rds` | `maintype_new` | 1–50 |
| pcw16 | `pcw16_combine.rds` | `maintype_new` | 1–50 |

```r
library(Seurat)
library(Signac)
library(harmony)
for (script in list.files("analysis", pattern = "[.]R$", full.names = TRUE)) {
  source(script)
}

data_dir <- "dataset/sc"
ref_dir <- "dataset/multiome"
ages <- unique(samples$age)
mapped <- setNames(vector("list", length(ages)), ages)
for (age in ages) {
  query <- integrate_age(prepare_age(age, data_dir))
  ref <- readRDS(file.path(ref_dir, paste0(age, "_combine.rds")))
  DefaultAssay(ref) <- "RNA"
  mapped[[age]] <- map_age(query, ref, age)
  name <- paste0("scRNA_", sub("pcw", "", age), "_combine.rds")
  saveRDS(mapped[[age]], file.path(data_dir, name))
}
scRNA <- merge_ages(mapped)
saveRDS(scRNA, file.path(data_dir, "scRNA_combine.rds"))
```

## Analysis settings

- All QC bounds are strict. Mitochondrial percentages use the `^MT-`
  prefix and retain the original fields `percent.mt` for PCW11 and
  `MT` for PCW14 and PCW16.
- LogNormalize uses a scale factor of 10,000. VST selects 2,000 genes.
  Anchor integration uses dimensions 1–30. Neighbor detection and UMAP
  use dimensions 1–20. Clustering uses resolution 0.25.
- The pooled workflow explicitly selects RNA before joining layers and
  normalizing. Clustering precedes Harmony correction by `batch`.
  The `new_age` groups are `pcw10_11`, `pcw14` and `pcw16_17`.

## Outputs

| Path | Contents |
| --- | --- |
| `dataset/sc/scRNA_combine.rds` | Pooled object with transferred labels and Harmony UMAP |
| `results/1C_umap.pdf` | Pooled scRNA-seq embedding |
| `results/S1B_markers.pdf` | Marker dot heatmap |
| `results/S1D_proportions.pdf` | Cell-type proportions per sample |
| `results/S1D_proportions.csv` | Counts and fractions exported by the plotting example |
