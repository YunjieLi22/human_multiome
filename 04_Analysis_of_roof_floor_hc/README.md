# Single-cell and multiome analysis of cochlear roof epithelial cells, floor epithelial cells and hair cells

## Figure guide

[Multiome](preprocessing/multiome/) · [scRNA-seq](preprocessing/scRNA/) · [Joint integration](integration/) · [Gene expression](expression/) · [Run instructions](#run)

| Panel | Workflow | Product |
| --- | --- | --- |
| 2A | [Plot integrated subtypes](figures/2A/plot_umap.R) | Joint UMAP by cell subtype |
| 2C | [Plot marker genes](figures/2C/plot_markers.R) | Scaled RNA expression and fraction of expressing cells |
| S3A | [Plot cell identities](figures/S3A/plot_types.R) | Major cell types and subtype UMAPs split by technology |
| S3B | [Plot gestational age](figures/S3B/plot_age.R) | Joint UMAP colored by technology and age |
| S3C | [Calculate proportions](figures/S3C/plot_proportions.R) | Subtype counts and relative proportions by technology and stage |
| S3D | [Plot expression](figures/S3D/plot_heatmap.R) | Ordered gene-by-subtype heatmap |
| S3, GO enrichment | [Plot selected terms](figures/S3_GO/plot_go.R) | GO terms by cell type. The panel letter was cropped in the reference image. |
| S3J | [Extract specific genes](expression/02_specific_genes.R), [summarize RNA](expression/03_stage_expression.R) and [plot both directions](figures/S3J/plot_specific.R) | Paired heatmaps of upregulated and downregulated genes |

## Analysis

| Step | Script | Method |
| --- | --- | --- |
| 1 | [Cluster multiome nuclei](preprocessing/multiome/01_cluster.R) | RNA PCA and ATAC TF-IDF/LSI, batch correction with Harmony, weighted nearest neighbors and UMAP |
| 2 | [Annotate multiome subtypes](preprocessing/multiome/02_annotate.R) | Transfer reviewed labels by barcode, apply cluster rules and save three stage references |
| 3 | [Cluster and map scRNA-seq cells](preprocessing/scRNA/01_map.R) | Split by batch, integrate with CCA and transfer stage-matched labels |
| 4 | [Refine scRNA-seq labels](preprocessing/scRNA/02_annotate.R) | Apply stage-specific cluster, expression and manual selection rules |
| 5 | [Integrate scRNA-seq stages](preprocessing/scRNA/03_integrate.R) | Integrate the three age groups and apply the original cell filters |
| 6 | [Combine technologies](integration/01_combine.R) | Integrate RNA across technologies, run Harmony and return joint labels to multiome nuclei by barcode |
| 7 | [Identify multiome markers](expression/01_markers.R) | Find positive RNA markers by multiome subtype and export filtered results |

[Historical stage rules](preprocessing/multiome/03_stage_rules.R) are optional functions for independently clustered reference objects. Their cluster numbers belong to those original objects. The main workflow reads the reviewed 14 and 16 PCW annotations directly.

## Inputs

Use this folder as the working directory. Install Seurat v5, SeuratObject, Signac, harmony with HarmonyMatrix support, Matrix, dplyr, ggplot2, scales, ComplexHeatmap and circlize. Interactive selection also uses gatepoints. Store input data under `data/`. Outputs go to `results/`.

| Path under data/ | Contents |
| --- | --- |
| `multiome/pbmc_integrated.rds` | Seurat object with RNA and ATAC assays, maintype_final, age, new_age and batch |
| `multiome/reh_14_combine_new.rds` and `multiome/reh_16_combine_new.rds` | Reviewed references with subtype_new and subtype_new1, respectively |
| `sc/scRNA_11.rds`, `sc/scRNA_14.rds`, `sc/scRNA_16.rds` | Stage-specific Seurat objects with RNA, maintype_new and batch. The first object corresponds to the original scRNA_11 variable. |
| `sc/reh_16_scRNA_filter.rds` | Optional reviewed 16 PCW object with subtype_new, maintype_new, age or new_age, and batch. Takes precedence over the rebuilt 16 PCW object. |
| `gates/*.txt` | Reviewed cell identifiers, one per line. See manual selections below. |
| `2C_genes.txt` and `S3D_genes.txt` | Ordered gene symbols, one per line, for each figure |
| `GO.tsv` | Selected terms in display order with celltype, term and unadjusted pvalue |
| `UP-gene.txt` and `Down DEGs.txt` | Original tab-separated gene lists with cell types as columns |
| `epithelial_data_10_celltype.rds` | Optional original S3J object with normalized RNA, new_age and subtype_merge. Otherwise the workflow subsets results/reh_merge.rds. |

## Run

### Clustering and integration

```bash
Rscript preprocessing/multiome/01_cluster.R
Rscript preprocessing/multiome/02_annotate.R
Rscript preprocessing/scRNA/01_map.R
Rscript preprocessing/scRNA/02_annotate.R
Rscript preprocessing/scRNA/03_integrate.R
Rscript integration/01_combine.R
Rscript expression/01_markers.R
```

The WNN graph uses RNA dimensions 1–40 and ATAC dimensions 2–40 at resolution 0.5. Stage-specific CCA uses 2,000 variable genes, dimensions 1–20 and resolution 0.5. Label transfer uses Harmony dimensions 1–50. The two anchor integrations use 2,000 features and dimensions 1–30, followed by Harmony UMAPs with dimensions 1–20. Marker discovery uses min.pct and logfc.threshold of 0.25, then adjusted P < 0.05 and avg_log2FC > 0.58.

The main outputs are `reh_multiome.rds`, `reh_scRNA.rds`, `reh_merge.rds` and `reh_multiome_final.rds`. The last object includes the joint labels. The plotting scripts retain SDC in the data and display it as LSDC.

### Manual selections

The source repeatedly reassigns SELECT during interactive review. [common.R](common.R) reads a separate barcode list for each assignment. Keys use the original source line number, for example `multi_108`, `sc_216` and `joint_65`. The extra intersection in the final MSDC rule also requires `joint_cells6.txt`. Missing lists generate warnings and leave the corresponding corrections unapplied. Labels remain provisional. Set the environment variable REH_STRICT to 1 to stop on missing selections.

To save a reviewed selection in an interactive R session, use the matching checkpoint and embedding.

```r
library(Seurat)
library(Signac)
source("common.R")
x <- readRDS("results/wnn.rds")
save_gate(x, "wnn.umap", "multi_108")
```

Use umap.cca for the stage-specific scRNA-seq objects and harmony.umap for sc_before_gates.rds and joint_before_gates.rds. Verify cluster numbering and cell identifiers before reusing saved selections. The 16 PCW cycling-cell rule now counts expressed markers per cell before cluster 8 is relabeled. It requires two of DIAPH3, TOP2A and MKI67 in floor cells. This corrects the order and matrix axis in the original code.

### Figure 2 and Figure S3

```bash
Rscript figures/2A/plot_umap.R
Rscript figures/2C/plot_markers.R
Rscript figures/S3A/plot_types.R
Rscript figures/S3B/plot_age.R
Rscript figures/S3C/plot_proportions.R
Rscript figures/S3D/plot_heatmap.R
Rscript figures/S3_GO/plot_go.R
```

The joint embedding and RNA summaries use subtype_merge. S3C counts cells within each technology and stage. The panel layouts were adapted from the reference images using the original palettes, DotPlot summaries and proportion code. The exact ordered marker lists for 2C and S3D were absent from the source. The GO plotting script requires a supplied table of selected terms and enrichment results.

### Figure S3J

```bash
Rscript expression/02_specific_genes.R
Rscript expression/03_stage_expression.R
Rscript figures/S3J/plot_specific.R
```

The two notebooks begin with precomputed differential gene lists. The upregulated branch removes rows containing missing values or Ensembl placeholders. The downregulated branch trims the first ten columns. Both retain genes present in exactly one cell-type list. The tables use RMC1, RMC2, MC, ISC.IDC, KOC, MSDC, SDC, HC, OSC.HeC and RC.

AverageExpression summarizes normalized RNA by age and subtype. The upregulated heatmap has 28 columns. The downregulated heatmap excludes MSDC cells and has 25 columns. Both omit the early MC and HC columns. The script scales each gene across groups before selecting display columns, clips Z-scores to ±2 and orders columns by subtype and then age. The two heatmaps share an expression scale and retain independent row counts.

Outputs include `S3J_up.csv`, `S3J_down.csv`, `S3J.rds` and `S3J.pdf`.

## Source files

The workflow consolidates `03_clustering_of_reh.R`, `09_reh_scRNA.R`, `reh_multiome_combine_scRNA.R`, `Figure3.R`, `2.上皮细胞差异基因-上调.ipynb` and `2.上皮细胞差异基因-下调.ipynb`. Figure numbering follows the supplied manuscript panels. Unrelated organoid and transcription factor analyses are excluded.
