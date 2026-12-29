# Single-nucleus multiome analysis of the developing human cochlea

## Figure guide

[Figure index](../README.md) · [Analysis](#contents) · [Plot from a merged object](#plot-from-a-merged-object) · [Source guide](SOURCE_MAP.tsv)

| Panels | Workflow | Products |
| --- | --- | --- |
| 1C | [Plot main cell types](figures/1C/plot_umap.R) on the pooled weighted nearest neighbor (WNN) embedding | UMAP of 11 main cell types |
| 1D | [Match RNA expression and ATAC gene activity](figures/1D/plot_markers.R) by marker and cell type | Dot plot with expression encoded by size and gene activity by color |
| S1D | [Calculate cell-type proportions](figures/S1D/plot_proportions.R) within each library | Stacked bars showing the percentage of each cell type per library |
| S1E | [Calculate library correlations](analysis/07_library_similarity.R) and [plot the snMultiome-seq row](figures/S1E/plot_library_similarity.R) | WNN UMAPs and Pearson correlation matrices for 10–11, 14 and 16–17 PCW |

## Contents

| Script | Analysis |
| --- | --- |
| [01_preprocess.R](analysis/01_preprocess.R) | Read paired 10x matrices and fragments, apply library-specific QC and merge technical replicates within each batch. |
| [02_integrate.R](analysis/02_integrate.R) | Run RNA PCA, ATAC LSI, Harmony correction, WNN and UMAP. |
| [03_maintypes.R](analysis/03_maintypes.R) | Cluster each age group and apply the reviewed main cell-type assignments. |
| [04_merge.R](analysis/04_merge.R) | Integrate the four age groups and finalize cell labels. |
| [05_gene_activity.R](analysis/05_gene_activity.R) | Check or rebuild fragment mappings when needed, calculate gene activity and identify RNA markers. |
| [06_motifs.R](analysis/06_motifs.R) | Optionally calculate chromVAR deviations using JASPAR 2022 vertebrate motifs. |
| [07_library_similarity.R](analysis/07_library_similarity.R) | Average RNA expression by library and compute within-stage Pearson correlations and P values. |

The [library table](config/libraries.tsv) maps 19 libraries to 12 batches
across four age groups. The [QC rules](config/qc_rules.R) retain each
library's cutoffs. The [cluster table](config/maintypes.tsv) records the
81 age-specific cluster assignments. The figure scripts share the
[cell-type order and colors](figures/common.R).

## Working directory

Run R from `Analysis_of_multiome/`. Each plotting script loads its shared
settings from this directory. The examples use local paths for data and
reviewed annotations. The input data and manual selections are separate
from the code.

### Plot from a merged object

Use a Seurat object with reviewed `maintype_final` labels. Figure 1C
requires `wnn.umap` and **tidydr**. Figure S1D requires a column that
identifies individual libraries and the **scales** package. Figure 1D
requires normalized `RNA` and `gene_activity` assays.

```r
library(Seurat)
library(Signac)
library(ggplot2)

source("figures/1C/plot_umap.R")
source("figures/S1D/plot_proportions.R")
source("figures/1D/plot_markers.R")

obj <- readRDS("results/merged.rds")
plot_1C(obj)
props <- plot_S1D(obj)
write.csv(props, "results/S1D_proportions.csv", row.names = FALSE)
```

**Figure S1D.** Each bar sums to 100% within the selected group. The
default uses `orig.ident`, which retains library IDs through merging.
Check this column in previously saved objects. If the IDs are stored
elsewhere, pass that column name as `group_by`. Use `sample_order` for the
ordered IDs and `labels` for their corresponding manuscript labels.
The source groups cells by `new_age`. Use `group_by = "new_age"` to recover
that grouping. The mapping from library IDs to the printed PCW and
replicate labels was unavailable.

**Figure 1D.** Install **readr**, **tidyr** and **reshape2**. Place the
original marker table at `data/markers_representative.csv` with one gene
symbol per row in the `genes` column, in display order. This input file
is supplied separately. To use another location, set `marker_file`.

```r
plot_1D(obj)
```

Following `Figure1.R` (lines 40–143), the script extracts `avg.exp.scaled`
from Seurat's RNA and gene activity dot plots and merges the tables by
`Gene` and `Celltype`. Dot size represents expression and the five-color
gradient represents gene activity. The plot uses the pooled object.

### Figure S1E — snMultiome-seq

Use a merged Seurat v5 object with a joined, normalized RNA data layer,
the pooled `wnn.umap` embedding and one identifier per library. Load Seurat
and Signac as above. Install Hmisc, ggplot2, ComplexHeatmap and circlize.

```r
source("analysis/07_library_similarity.R")
source("figures/S1E/plot_library_similarity.R")

# Use the notebook object with its original sample field.
obj <- readRDS("data/all_combine_new.rds")
similarity <- library_similarity(obj, sample_col = "sample")
plot_S1E(similarity)
```

For the object produced by this repository, use the following alternative.
Each call writes to the same output directory by default.

```r
obj <- readRDS("results/merged.rds")
similarity <- library_similarity(obj, sample_col = "orig.ident")
plot_S1E(similarity)
```

| Stage | Library prefixes | Expected libraries |
| --- | --- | ---: |
| 10–11 PCW | `pcw11` or `pcw10` | 5 |
| 14 PCW | `pcw14` | 5 |
| 16–17 PCW | `pcw16` or `pcw17` | 9 |

The notebook stores the late libraries under `pcw16`. The repository
manifest uses both `pcw16` and `pcw17`. The script accepts both naming
schemes and keeps technical replicates separate. To reproduce the printed
axis labels, pass `labels` to `plot_S1E()` as a named character vector
with original library IDs as names. The default shows the stored IDs.

Seurat AverageExpression computes each library's mean expression across
cells for every RNA gene. Hmisc rcorr compares library columns across
genes within each stage. The WNN coordinates are shared across stages.
Bubble color and radius show absolute Pearson correlation. Text shows
the signed coefficient rounded to two decimals. Stars indicate unadjusted
P values below 0.05 (`*`), 0.01 (`**`) and 0.001 (`***`). The diagonal has no
significance test. Run `plot_S1E()` alone to redraw the top row from disk.

### Run the analysis from raw data

Use Seurat v5, Signac, hdf5r, dplyr and a Harmony version that exports
`HarmonyMatrix()`. Place the matrices, bgzip-compressed fragments and
their Tabix indexes under `data_dir` using the filenames in the library
table. Use hg38 coordinates.

```r
library(Seurat)
library(Signac)
library(harmony)
library(EnsDb.Hsapiens.v86)
library(GenomeInfoDb)
library(GenomicRanges)

for (script in list.files("analysis", pattern = "[.]R$", full.names = TRUE)) {
  source(script)
}
data_dir <- "path/to/multiome_data"
ages <- unique(libraries$age)
objects <- setNames(lapply(ages, function(age) {
  batches <- prepare_age(age, data_dir)
  cluster_age(integrate_wnn(batches), age)
}), ages)
```

Review cluster identities before applying the table. Rerunning the
analysis can change cluster numbers. For PCW16, provide the cell IDs
selected for cluster 20, one per line. The optional `select_cells()`
helper uses **gatepoints** for interactive selection. For PCW17 and
the pooled object, use named character vectors with cell IDs as names
and reviewed cell types as values. Use `NULL` if review requires no
overrides. The original scripts reuse `SELECT` for multiple assignments
without saving the individual gates.

```r
mitotic_ids <- readLines("inputs/pcw16_cluster20.txt")
pcw17_edits <- readRDS("inputs/pcw17_edits.rds")
for (age in ages) {
  objects[[age]] <- label_age(
    objects[[age]], age,
    mitotic_ids = if (age == "pcw16") mitotic_ids else NULL,
    overrides = if (age == "pcw17") pcw17_edits else NULL
  )
}
obj <- merge_ages(objects)
```

The original merge uses `maintype_new` without defining it. If that field
is available, use it as the default in `finalize_types()`. The example
below uses `maintype` after review. Apply any age, batch or prior-label
restrictions to the selected cell IDs before recording the final edits.

```r
final_edits <- readRDS("inputs/final_edits.rds")
obj <- finalize_types(obj, baseline = "maintype", overrides = final_edits)
obj <- add_gene_activity(obj)
dir.create("results", showWarnings = FALSE)
saveRDS(obj, "results/merged.rds")

markers <- find_markers(obj)
write.csv(markers$all, "results/multiome_all_markers.csv", row.names = FALSE)
write.csv(markers$top20, "results/multiome_all_markers_top20.csv", row.names = FALSE)
```

The first 20 markers per type are candidates for review. Figure 1D uses
the genes in `data/markers_representative.csv`. If fragment mappings need repair,
run `obj <- rebuild_fragments(obj, data_dir, "results/fragments")` before
`add_gene_activity()`. This optional step uses **data.table**, **R.utils**
and **Rsamtools** and expects cell IDs in the form `library_id#barcode`.

For the optional motif analysis, load **JASPAR2022**, **TFBSTools**,
**BSgenome.Hsapiens.UCSC.hg38** and **chromVAR**. Install **future**
and **BiocParallel**, then run `all_combine <- motif_deviations(obj)`.

## Analysis settings

- In 12 source filters, a comma after the TSS cutoff separated the
  remaining RNA feature and mitochondrial conditions. The combined
  filters use `&` throughout. Check retained cell counts against the
  original analysis because this correction can affect cell inclusion.
- The workflow prefixes cell IDs with library IDs before merging and
  joins RNA layers for all replicate batches. It uses the supplied WNN
  workflow for PCW14. The source references external helpers
  `rename_cells_simple()` and `runWNN_UMAP()` without defining them.
- Within each age, WNN uses RNA dimensions 1–40 and ATAC dimensions 2–40.
  The pooled analysis uses 1–30 and 2–30. Clustering uses the `wsnn` graph
  at resolution 0.20 for PCW14 and 0.15 for the other groups.
- The PCW11 table follows the original assignment order for overlapping
  clusters 3, 11 and 9. They resolve to fibroblast, pericyte and roof
  epithelial cell, respectively.

## Outputs

| Path | Contents |
| --- | --- |
| `results/1C_umap.pdf` | Main cell types on the pooled embedding, with the nucleus count read from the object |
| `results/1D_markers.pdf` | RNA expression and gene activity for the supplied ordered markers |
| `results/markers_multiome_combine.csv` | Matched Expression and Activities values by Gene and Celltype for Figure 1D |
| `results/S1D_proportions.pdf` | Cell-type proportions per library |
| `results/S1D_proportions.csv` | Counts and fractions for each library and cell type, saved by the example above |
| `results/S1E/mean_RNA.rds` | Gene-by-library average RNA expression |
| `results/S1E/pcw*_r.csv`, `results/S1E/pcw*_p.csv` | Three Pearson matrices and their P-value matrices |
| `results/S1E/library_similarity.rds` | Grouped coordinates, correlations, P values and labels for redrawing |
| `results/S1E/S1E_snMultiome.pdf` | Three paired UMAPs and correlation plots, snMultiome-seq row only |
