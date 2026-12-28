# Mesenchymal analysis

## Figure guide

[Figure index](../README.md) · [Integration and markers](integration/step1.R) · [AUC plot](scenicplus/plot_regulon_auc.py)

| Panels | Workflow | Products |
| --- | --- | --- |
| 5A-C, S7A-C | Map and integrate cells, characterize subtype markers and examine functional enrichment | Embeddings, marker summaries and subtype plots. Some analyses are interactive. |
| 5G | [Score pathways](progeny/progeny.R) and [plot activity by subtype and age](figures/5G/progeny_plot.R) | Mean activity tables and a six-pathway plot (PDF and PNG) |
| 5H | [Export inputs](scenicplus/export_inputs.R), [fit topics](scenicplus/fit_cistopic_and_dar.py), run SCENIC+ and summarize direct regulons | Paired activity scores and TF expression |
| S7G | [Prepare intervals](figures/S7/01_prepare.R) and [plot tracks](figures/S7/02_plot.R) | Locus-level accessibility and expression views |

Use Seurat and Signac for object preparation, pycisTopic and SCENIC+ for regulatory analysis, and h5py and XlsxWriter for tabular export. For a compact workbook, use [subtype aggregation](scenicplus/auc/aggregate_auc_direct.py) followed by [TF selection](scenicplus/auc/select_auc_tfs.py). The workbook `AUC_direct_by_subtype.xlsx` holds Gene_direct and Region_direct plus Gene_selected and Region_selected after selection with openpyxl. Each row is scaled across subtype means to the unit interval. Constant rows are zero. The independent [cell-level export](scenicplus/auc/extract_auc_direct.py) is substantially larger.

Figure 5H uses the selected direct +/+ regulons. Color represents gene-based AUC and dot size represents region-based AUC. The plot script uses NCAM2, SPP1 and THSD4 for clusters 2, 3 and 6. The manuscript uses PDZRN4, INPP4B and FOXD1 at those positions. Confirm cluster membership before comparing labels.

## Contents
- `integration/step1.R` preserves the original mapping, integration, UMAP,
  marker, heatmap and GO analysis script.
- `progeny/progeny.R` computes human PROGENy scores and group means.
- `figures/5G/progeny_plot.R` draws Figure 5G from the age-by-subtype table.
- `scenicplus/export_inputs.R` exports aligned RNA, ATAC, metadata and BED
  inputs for each age and the combined dataset.
- `scenicplus/fit_cistopic_and_dar.py` fits cisTopic and exports subtype DAR
  region sets. Run with `--work WORK_DIR --mallet MALLET_EXECUTABLE --jobs N
  --memory MEMORY`. WORK_DIR must contain the exported matrices and tables.
- `scenicplus/config.template.yaml` records the combined SCENIC+ settings.
  Replace SCENIC_ROOT with the SCENIC working directory and adjust inputs,
  output paths and allocated CPU count for each run. Use the installed
  SCENIC+ Snakemake workflow with the resulting configuration.
- `scenicplus/plot_regulon_auc.py` produces the selected TF AUC dot plot.
  Supply `--project PROJECT --dataset combined --output OUTPUT`.
- `scenicplus/auc` contains AUC extraction, subtype aggregation and TF selection.
  Set SCENIC_OUT to the SCENIC+ result directory and AUC_OUT to an existing
  output directory before running these scripts.
- `figures/S7` contains coverage, gene annotation, expression and motif-logo
  scripts, including the reusable TF-target plotter.

## Figure 5G — PROGENy pathway activity

Run from the `Analysis_of_fibroblast` code directory with Seurat v5 and
the Bioconductor package `progeny`. Set `MESENCHYMAL_WORKDIR` to the analysis
directory. Use the integrated fibroblast Seurat object `m_merge` in memory
or save it as `data/m_merge.rds` there. The in-memory object takes precedence.
The RNA assay must contain normalized expression in the data layer with
human gene symbols. The scoring step converts this layer to a dense matrix.

```r
# Replace this example with your analysis directory.
Sys.setenv(MESENCHYMAL_WORKDIR = "E:/human multiome/analysis")
source("progeny/progeny.R")
source("figures/5G/progeny_plot.R")
```

The first script joins RNA layers and scores each cell with the human model
(`top = 500`, `perm = 1`, `scale = FALSE`). Seurat scales each pathway across
cells before averaging. The script adds the `progeny` assay to the in-memory
object and writes two tables under `MESENCHYMAL_WORKDIR/progeny/`.

- `activity_by_subtype.csv` pools cells across ages within each subtype.
- `activity_by_age_subtype.csv` contains one row per subtype and age. The
  plotting script can run independently from this table using base R.

For the optional model weight densities and subtype heatmap, set
`options(progeny.diagnostics = TRUE)` before scoring. These plots require
dplyr, ggplot2, ComplexHeatmap and circlize. The density plot uses the top
200 genes per pathway by p-value, including ties.

The plot requires all 27 combinations of `subtype_use` (Mesenchymal_0 through
Mesenchymal_8) and `new_age` (pcw10_11, pcw14, pcw16_17). Within each subtype,
rows run from 10–11 to 14 to 16–17 PCW. The first strip and points identify
subtypes. The second strip identifies age. Each segment connects zero to
the mean standardized pathway activity. Androgen, EGFR, PI3K, TGFβ, TNFα
and WNT have independent horizontal scales.

**Check labels before publication.** The `markers` vector follows the supplied
panel from top to bottom, assuming clusters 0–8 in order. Verify it against
the integration metadata, especially clusters 2, 3 and 6 (see Figure 5H).
Changing these display labels leaves group membership unchanged.

Outputs are `figures/5G/Figure_5G.pdf` and `figures/5G/Figure_5G.png`
(300 dpi) under `MESENCHYMAL_WORKDIR`.

## Working directory
Set MESENCHYMAL_WORKDIR to a separate analysis directory with a data subdirectory
containing the original Seurat objects. Run the R integration and export scripts
from that directory. The integration script preserves the original interactive
analysis sequence and requires its packages and input objects. Set
MESENCHYMAL_FRAGMENTS to the fragment directory for S7 plots. The S7 scripts
also require the SCENIC+ result files under scenic/combined/scenicplus_outs.

The original analysis includes alternative age-specific and combined runs.
The generic cisTopic script uses the work directory name as the project name.
No large data, model files or generated plots are copied into this code directory.
Figure 5G plotting was tested with synthetic data. The full workflow has not been run on the study data.

To render the combined configuration, run
`python scenicplus/render_config.py --root SCENIC_WORKDIR --output config.yaml`.
Check that the referenced motif databases and annotation files exist under
that root before using the installed SCENIC+ workflow. The template records
the original CPU setting, which should be adjusted to the allocated resources.

The integration script expects `data/` under its working directory and writes
relative outputs there. Create the corresponding figure output directories
before running. Several exploratory sections in the original R script depend
on objects created interactively; review these sections before a full rerun.
