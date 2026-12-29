# Cross-species analysis of cochlear cell types and gene expression

## Figure guide

[Human–mouse comparison](Human_Mouse/README.md) · [Human–macaque comparison](Human_Macaque/README.md)

| Panels | Comparison | Workflow | Products |
| --- | --- | --- | --- |
| 7H | Human–mouse | [Prepare annotations](Human_Mouse/analysis/01_umap.R) · [Plot UMAPs](Human_Mouse/figures/7H/plot_umap.R) | Shared embedding colored by species and cell type |
| 7I | Human–mouse | [Compare marker sets](Human_Mouse/analysis/02_markers.R) · [Plot heatmaps](Human_Mouse/figures/7I/plot_markers.R) | Conserved and species-restricted markers by cell type |
| S11G | Human–mouse | [Plot supplied weights](Human_Mouse/figures/S11G/plot_links.R) | Cell-type correspondence diagram |
| S12A | Human–mouse | [Calculate average expression](Human_Mouse/analysis/03_deafness.R) · [Plot heatmaps](Human_Mouse/figures/S12A/plot_deafness.R) | Deafness genes grouped by clinical category |
| S12B | Human–mouse | [Plot supplied expression values](Human_Mouse/figures/S12B/plot_candidates.R) | Selected genes across cochlear cell types |
| S12G | Human–macaque | [Prepare macaque data](Human_Macaque/analysis/01_prepare.R) · [Plot UMAP](Human_Macaque/figures/S12G/plot_umap.R) | Adult macaque cochlear cell types |
| S12H | Human–macaque | [Plot expression by age](Human_Macaque/figures/S12H/plot_expression.R) | LPAR3 and VIPR2 expression at 1, 5 and 11 years |

## Scope and reproducibility

The human–mouse workflow starts from integrated Seurat objects and precomputed markers. The macaque workflow examines two genes of interest from the human study in an independently annotated macaque atlas. It uses the existing macaque embedding and age labels.

The four source notebooks cover **7H, 7I, S12A, S12G and S12H**. The **S11G and S12B** scripts are additional plotting templates based on the panel images. They require the original link weights and selected expression values, respectively. Their upstream calculations were absent from the notebooks.

## Run

Open the relevant comparison folder as the working directory. Follow its README for input filenames, package requirements and commands. Each workflow reads local files from `data/` and writes intermediate RDS objects and PDF panels to `results/`. Data files are distributed separately.
