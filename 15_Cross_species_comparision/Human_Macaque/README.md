# Expression of human candidate genes in the adult macaque cochlea

[Figure index](../README.md) · [Analysis](analysis/) · [Figures](figures/) · [Run instructions](#run)

## Figure guide

| Panel | Workflow | Product |
| --- | --- | --- |
| S12G | [Plot cell types](figures/S12G/plot_umap.R) | Adult macaque cochlear UMAP |
| S12H | [Plot LPAR3 and VIPR2](figures/S12H/plot_expression.R) | Age-stratified expression dot plots |

## Inputs

The source notebook is `5.Adult.macaque.cochleae分群.基因可视化.ipynb`. This follow-up examines LPAR3 and VIPR2 in macaque cells. The human comparison is contextual. No human expression matrix enters these scripts.

Use `Human_Macaque/` as the working directory. Install Seurat, ggplot2, ggrepel and patchwork. Place `seurat.macaque.maintype.rds.gz` under `data/`. The Seurat object must include a saved UMAP, the metadata fields `classification_big_final` and `age`, and both genes in the default assay.

## Run

```bash
Rscript analysis/01_prepare.R
Rscript figures/S12G/plot_umap.R
Rscript figures/S12H/plot_expression.R
```

[Prepare the macaque object](analysis/01_prepare.R) checks the original annotations and stores the object, genes and sample groups in `results/macaque.rds`. The two plotting scripts export `results/S12G.pdf` and `results/S12H.pdf`.

## Analysis settings

| Age | Values in `age` |
| --- | --- |
| 1 year | `macaque_1Y` |
| 5 years | `macaque_5Y_2`, `macaque_5Y_1_1`, `macaque_5Y_1_2` |
| 11 years | `macaque_11Y` |

S12G uses the existing cell labels and embedding. S12H pools the three five-year sample labels before computing Seurat DotPlot summaries. Dot size represents the percentage of expressing cells. Color represents average expression scaled across cell types separately within each age group. Compare relative cell-type patterns within each age group. The colors do not measure absolute expression changes across ages.
