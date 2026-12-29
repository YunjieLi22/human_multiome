# Human–mouse comparison of cochlear cell types

[Figure index](../README.md) · [Analysis](analysis/) · [Figures](figures/) · [Run instructions](#run)

## Figure guide

| Panel | Source | Analysis | Plot |
| --- | --- | --- | --- |
| 7H | `3.umap可视化.ipynb` | [Prepare the integrated UMAP](analysis/01_umap.R) | [Species and cell types](figures/7H/plot_umap.R) |
| 7I | `3.差异基因.ipynb` | [Compare marker sets](analysis/02_markers.R) | [Paired RNA heatmaps](figures/7I/plot_markers.R) |
| S11G | Additional template | Original link table required | [Alluvial diagram](figures/S11G/plot_links.R) |
| S12A | `3.疾病基因表达.ipynb` | [Summarize deafness genes](analysis/03_deafness.R) | [Paired heatmaps](figures/S12A/plot_deafness.R) |
| S12B | Additional template | Original gene selection and values required | [Candidate gene heatmaps](figures/S12B/plot_candidates.R) |

## Inputs

Use `Human_Mouse/` as the working directory. Install Seurat v5, ggplot2, patchwork and pheatmap. S11G also requires ggalluvial.

| File under `data/` | Required content |
| --- | --- |
| `integrated.human.mouse.data.rds` | Seurat object with UMAP, `dataset` and `celltype2` for 7H |
| `integrated.lognorm_pb_1_3.R4.1.rds` | Seurat object with RNA, `dataset`, `celltype` and harmonized gene identifiers for 7I and S12A |
| `human_mouse_cells_markers_rna_wilcox.rds` | Ordered list of human then mouse marker tables with `cluster`, `gene`, `avg_log2FC` and `p_val` |
| `all_HL_genes.rds` | Original ordered, named list of deafness gene sets |

## Run

Run each pair independently. [Shared cell-type definitions](analysis/00_cell_types.R) are loaded automatically.

```bash
Rscript analysis/01_umap.R
Rscript figures/7H/plot_umap.R

Rscript analysis/02_markers.R
Rscript figures/7I/plot_markers.R

Rscript analysis/03_deafness.R
Rscript figures/S12A/plot_deafness.R
```

The intermediate files are `results/7H_atlas.rds`, `results/7I_markers.rds` and `results/S12A_expression.rds`. Each figure script writes `results/<panel>.pdf`.

## Analysis settings

- **7H** uses the saved UMAP coordinates. The two datasets are `human_pcw16_17` and `mouse_Trex`.
- **7I** uses the first marker table as human, consistent with the dataset selected in the source under the legacy variable name `macaque_data`. Confirm this order when replacing the input. Markers pass both `avg_log2FC > 0.585` and unadjusted `p_val < 0.05`. Within each of 14 matched cell types, intersections define conserved markers and set differences define species-restricted markers. A marker can belong to different categories across cell types. Absence from a marker list does not imply absence of expression.
- **7I display** samples up to 50 cells per type per species, runs RNA ScaleData with its default feature selection and aligns the shared scaled features in each pair. The script uses each species' own identities and keeps human on the left throughout, correcting the reversed human-only row in the notebook.
- **S12A** renames the auditory neuropathy and modifier sets, removes mitochondrial and Jervell–Lange-Nielsen sets, then drops entries 6–9 from the remaining list. Preserve list order. The first annotation for each gene is retained. RNA layers are joined where applicable, normalized and averaged by cell type. Shared genes appear in rows, with within-species gene Z-scores clipped to ±3 for display. Constant rows are shown at zero.
- The original key `Fibroblats` is preserved for compatibility. The same source label `MC` maps to marginal cells in human and fibroblasts in mouse.

## Additional plotting templates

These scripts only render supplied data. Use tab-separated files with headers. Cell-type abbreviations follow the displayed order below.

```text
RMC  MC  ISC/IDC  KOC  IPhC/IBC  PC/DC  HC  OSC/HeC  RC  M  MeC  SGN  GC  Fib
```

| File | Columns | Interpretation |
| --- | --- | --- |
| `data/S11G_links.tsv` | `Human`, `Mouse`, `Weight` | One row per link with a nonnegative numeric width. Use the original weights. |
| `data/S12B_expression.tsv` | `Species`, `CellType`, `Gene`, `Expression` | One numeric display value per Human or Mouse cell-type and gene combination. List each species' symbols in plot order. |

```bash
Rscript figures/S11G/plot_links.R
Rscript figures/S12B/plot_candidates.R
```

The templates do not infer correspondence scores, run statistical tests or choose candidate genes. The pathway annotations in the S12B screenshot require additional metadata.
