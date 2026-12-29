# Cell-cell communication analysis

## Figure guide

[Figure index](../README.md) · [Annotation and niche extraction](analysis/extract_niches.R) · [CellChat analysis](analysis/cellchat.R) · [Source guide](SOURCE_MAP.tsv)

| Panels | Workflow | Products |
| --- | --- | --- |
| 6A-D | [Compare signaling roles](figures/6A-D/plot_scatter.R) at 10–11 and 16–17 PCW | Scatter plots for the SV (A), RMC (B), Floor (C) and SGN (D) niches |
| 6E | [Plot cluster means](figures/6E/plot_clusters.R) and [map clusters to pathways](figures/6E/plot_sankey.R) | A 12-cluster ligand–receptor (LR) dot plot and a Sankey diagram |
| 6F | [Plot selected Floor interactions](figures/6F/plot_chord.R) | A chord diagram for selected FLRT2, TENM2 and TENM3 pairs |
| S9B | [Plot filtered LR pairs](figures/S9/plot_S9B.R) | A dot plot showing communication probability and expression level |
| S10A | [Prepare the network](figures/S10/prepare_pairs.R) and [plot PTN–PTPRZ1](figures/S10/plot_S10A.R) | A CellChat chord diagram for the SV niche |
| S10C | [Prepare the network](figures/S10/prepare_pairs.R) and [plot EFNA5–EPHA5](figures/S10/plot_S10C.R) | A CellChat chord diagram for the SGN niche |

## Contents

- [extract_niches.R](analysis/extract_niches.R) transfers subtype labels to
  the parent object, aligns them to the RNA cells and prepares both the
  age-specific niches and the pooled LR inputs.
- [cellchat.R](analysis/cellchat.R) fits networks from the prepared inputs,
  matches receptors to markers and clusters LR pairs.

## Working directory

Start R in `Analysis_of_CellChat/` with the original objects in memory.
Run the three steps in order. Sourcing the scripts only defines functions
and constants. Use normalized RNA with a single data layer for CellChat.

### 1. Transfer subtype labels to the parent object

```r
library(Seurat)
source("analysis/extract_niches.R")

all_combine <- annotate_cells(
  all_combine, dchc_all, reh_metadata, mesen_metadata,
  endo_fina, glial_fina, immunocyte_fina
)
snRNA <- transfer_to_snRNA(all_combine, snRNA)
table(snRNA$new_age, snRNA$cellchat_type)
```

The parent starts with `maintype_final`. The script applies REH
(`subtype_merge`), DCHC (`newtype_final` collapsed into domains) and
mesenchymal (`subtype_use`) labels by cell ID, followed by endothelial,
glial and immune `merge_type` labels in that order. Later matches take
precedence. Unmatched parent cells keep their broad labels.

For the last three groups and the transfer to an existing `snRNA` object,
the script checks exact cell IDs first, then matches different prefixes
using `new_age` and the barcode after the last `#`. Ambiguous matches stop
the transfer. Every RNA cell must map to the parent. RNA expression and
cell order are preserved. If the parent itself is the intended RNA input,
use `snRNA <- all_combine` in place of the transfer call.

### 2. Extract niches and pooled LR inputs

```r
sv_input    <- extract_niche(snRNA, "SV")
rmc_input   <- extract_niche(snRNA, "RMC")
floor_input <- extract_niche(snRNA, "Floor")
sgn_input   <- extract_niche(snRNA, "SGN")
lr_input    <- extract_lr(snRNA)
```

Each niche contains `PCW11` (10–11 PCW) and `PCW16` (16–17 PCW).
Use `names(niches)` and `names(subsets)` for the other selections.
The pooled input uses all ages and the original sender and receiver sets.
It is prepared directly from the annotated RNA cells because the four
broad niches overlap. To resume later, save a complete input with
`saveRDS(sv_input, "sv_input.rds")` and restore it with `readRDS()`.

### 3. Run CellChat on the prepared inputs

```r
library(CellChat)
source("analysis/cellchat.R")
out <- "results"

sv           <- analyze_niche(sv_input, out = out)
rmc          <- analyze_niche(rmc_input, out = out)
floor_result <- analyze_niche(floor_input, out = out)
sgn          <- analyze_niche(sgn_input, out = out)
pooled       <- analyze_lr(lr_input, out = out)
```

### Figure 6A-D

```r
library(ggplot2)
library(patchwork)

# Select sv, rmc, floor_result or sgn for the current panel.
pair <- sv
cellchat1 <- pair$PCW11
cellchat2 <- pair$PCW16
```

Run section 01 of [plot_scatter.R](figures/6A-D/plot_scatter.R), then
choose one layout and one export. Both ages share a point-size scale.

| Panel | Niche | Layout | Export section |
| --- | --- | --- | --- |
| 6A | SV | Side by side | 04 |
| 6B | RMC | Side by side | 06 |
| 6C | Floor | Side by side | 05 |
| 6D | SGN | Stacked | 03 |

To save the Seurat subsets without fitting a model, use
`extract_niche(snRNA, "SV", out = "subsets")`. Each call returns
`PCW11` (10–11 PCW) and `PCW16` (16–17 PCW).

### Figures 6E-F, S9B and S10A/C

```r
# Figure 6E
final_cluster_table_k12 <- pooled$clusters$table
expression_cluster_means <- pooled$clusters$expression_cluster_means
prob_cluster_means <- pooled$clusters$prob_cluster_means

# Figure S9B
expression_final <- pooled$expression_final
prob_final <- pooled$prob_final

# Start each chord plot workflow with the pooled network.
cellchat <- pooled$cellchat
```

Load ggplot2, ggalluvial, grid, ComplexHeatmap, circlize and dplyr for these
panels. Check the original PDF paths under `E:/human multiome/pictures/new/cellchat/`
before exporting. The analysis writes results only when `out` is supplied.

- **6E** uses k = 12. Cluster nonzero LR expression rows before applying
  the display filter. Reuse `cluster_lr(pooled$matrices, pooled$df_final, k = 8)`
  or set k = 10 to explore the other original choices.
- **S9B** retains LR pairs with maximum expression and maximum probability
  each at least 0.01.
- **6F** passes three Floor senders and nine receivers directly to
  `netVisual_bubble()`. The script caps probabilities at 0.3 in the active
  object. Check the link colors after aggregation.
- **S10A/C** reset `cellchat <- pooled$cellchat` and run section 01 of
  [prepare_pairs.R](figures/S10/prepare_pairs.R). For S10A set
  `pathways.show <- "PTN"` and run the extraction line only. For S10C use
  the original EPHA assignment and extract again. Check that rows 1 and 23
  identify PTN–PTPRZ1 and EFNA5–EPHA5 in their respective tables.

### Analysis choices

The pooled workflow uses all ages and the expanded set of 34 sender–receiver
combinations. It matches receptor subunits to each receiver's own positive
markers. CellChat uses the human database, PPI smoothing, triMean and
`raw.use = FALSE`. The original marker thresholds and k-means seed of 123
are retained. Each group and age has a separate result.

For the additional epithelial analyses, use `analyze_lr(extract_lr(snRNA, age = "PCW11"))`
or change the age to `"PCW16"`. These use k = 8 and the input object's active identities
for receiver marker testing. Check those identities before running.

[Source guide](SOURCE_MAP.tsv) maps the refactored functions and plot sections
to the original script. Synthetic tests covered the LR matrices, display
filter and clustering. Full CellChat inference requires the study data.
