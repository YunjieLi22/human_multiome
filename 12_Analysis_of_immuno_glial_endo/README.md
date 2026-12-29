# Figure S8

## Panel guide

[Figure index](../README.md) · [Reference mapping](01_map_integrate.R)

| Panels | Input lineage | Downstream script | Products |
| --- | --- | --- | --- |
| A-C, E | Immune | [CCA](02_Immunocyte.R) | UMAP, marker heatmap, proportions and cytokine dot plot |
| F-H | Endothelial | [RPCA](02_endo.R) | UMAP, marker heatmap and proportions |
| J-M | Glial | [Harmony](02_glial.R) | UMAP, marker heatmap, glial marker dot plot and proportions |

The mapping step assigns reference labels to query cells. The downstream scripts read mapped objects from `mapped_integrated_all_ages/` and write panel PDFs and CSV tables under `figures/` in the working directory. The final RDS files are also saved in the working directory.

For the glial and immune heatmaps, positive RNA markers require a minimum detection fraction of 0.10 and a log fold-change threshold of log2(1.5). The first 20 returned markers per group define the displayed genes. The proportions use the cell total within each modality and age group as the denominator. The plotting code groups PCW17 with PCW16. Panels D, I and N require separate spatial image assets.

These scripts analyze immune, endothelial and glial cells for Figure S8.

- `01_map_integrate.R` transfers subtype labels from the reference objects and
  integrates the query cells by batch using RPCA, CCA and Harmony.
- `02_endo.R` uses RPCA for endothelial UMAP and produces proportion and heatmap panels.
- `02_Immunocyte.R` uses CCA and produces UMAP, proportion, heatmap and dotplot panels.
  The four immune labels are PSAP+ M, BMP5+ M, SOX6+ M and Mitotic M
  (Cycling M in panel E).
- `02_glial.R` uses Harmony and pools Glial_0 and Glial_1 as Glial_1 (PLP1+ GC).
  The original IDs are retained in `merge_type_original`. UMAP colors, cell
  proportions, marker tests, the heatmap and the dot plot use these four groups
  in order: PLP1+ GC, GRIK1+ GC, Mitotic GC and EYA4+ GC.

## Inputs and execution

Set COCHLEA_ENDO_WORKDIR to a separate analysis directory. Place the original
`combined.rds`, `combine_endo.rds`, `combine_glial.rds` and
`combine_immunocyte_filtered.rds` in its `data/` subdirectory. Run
`Rscript 01_map_integrate.R`, then the three 02 scripts. The first script writes
`mapped_integrated_all_ages/` under the work directory. The 02 scripts write
RDS objects and figures there as well.

R packages include Seurat, Signac, ggplot2, dplyr, ComplexHeatmap, circlize,
harmony and the other libraries imported in the scripts. The original
integration is memory intensive. The organized scripts use sequential future
execution. Original images and source RDS files were left unchanged.

The microscopy image panels in the supplied figure have no corresponding
image-processing scripts in the inspected directory. They require the original
microscopy assets for assembly. The scripts have not been run.
