# Single-cell analysis of human cochlear organoids

## Figure guide

[Figure index](../README.md) · [NFIB overexpression](NFIB_OE/) · [NFIB instructions](#run) · [AP_IRX2 OE](AP_IRX2_OE/) · [AP_IRX2 OE instructions](#run-ap_irx2-oe)

| Panels | Module | Workflow | Products |
| --- | --- | --- | --- |
| 3I | AP_IRX2 OE | [Plot organoid cell types and markers](AP_IRX2_OE/figures/3I/plot_umap.R) | Shared UMAP with MYO7A and MYO15A expression |
| 3J | AP_IRX2 OE | [Split the UMAP by condition](AP_IRX2_OE/figures/3J/plot_conditions.R) | Four experimental groups on the same coordinates |
| 3K | AP_IRX2 OE | [Intersect the gene sets](AP_IRX2_OE/analysis/05_intersections.R) and [plot the expression blocks](AP_IRX2_OE/figures/3K/plot_intersections.R) | UpSet diagram and two-condition organoid heatmap |
| 3L | AP_IRX2 OE | [Plot functional enrichment](AP_IRX2_OE/figures/3L/plot_enrichment.R) | Eight selected biological processes |
| S4G | NFIB OE | [Map organoid cells](NFIB_OE/analysis/03_mapping.R) and [plot the projections](NFIB_OE/figures/S4G/plot_mapping.R) | Control and NFIB-overexpressing cells on the fetal epithelial UMAP |
| S4I | NFIB OE | [Summarize expression](NFIB_OE/analysis/04_expression.R) and [plot the heatmap](NFIB_OE/figures/S4I/plot_expression.R) | Three blocks of selected genes in mapped ISC/IDC and KOC cells |

## NFIB overexpression

### Contents

| Script | Role |
| --- | --- |
| [01_preprocess.R](NFIB_OE/analysis/01_preprocess.R) | Read the Con2 and NFIB matrices, calculate mitochondrial percentages and filter cells. |
| [02_integrate.R](NFIB_OE/analysis/02_integrate.R) | Integrate the two libraries with SCTransform and compute PCA, clusters and UMAP. |
| [03_mapping.R](NFIB_OE/analysis/03_mapping.R) | Transfer fetal epithelial labels with Seurat and project organoid cells onto the reference embedding. |
| [04_expression.R](NFIB_OE/analysis/04_expression.R) | Pool the two selected cell types within each condition and calculate RNA averages and scaled values. |
| [run.R](NFIB_OE/run.R) | Run the analysis and save both panels, or redraw the panels from saved results. |

### Working directory

Run commands from `Analysis_of_organoid/`, the directory containing this README.
Use R with Seurat v5, sctransform, ggplot2, ComplexHeatmap and circlize.
Use Signac if required by the reference object. All paths below are examples.

### Inputs

- **Fetal epithelial reference.** Supply the Seurat object called `reh_merge`
  in the original mapping script, saved here as `data/reh_merge.rds`. It
  needs normalized RNA, RNA variable features, PCA loadings, a Harmony
  reduction with at least 20 dimensions and `subtype_merge` labels.
- **Raw libraries.** Supply the Cell Ranger parent directory containing
  `Con2/filtered_feature_bc_matrix/` and `NFIB/filtered_feature_bc_matrix/`.
- **Prepared query.** Alternatively, supply `organoid_nfib.rds` with RNA
  counts and condition IDs `con` and `NFIB` in `batch` or `orig.ident`.

### Run

Start from the two Cell Ranger matrices with the following command.

```bash
Rscript NFIB_OE/run.R raw data/1.CellRanger data/reh_merge.rds
```

To use the previously prepared organoid object, start at mapping instead.

```bash
Rscript NFIB_OE/run.R prepared data/organoid_nfib.rds data/reh_merge.rds
```

To redraw both figures after either analysis, reuse the saved objects.

```bash
Rscript NFIB_OE/run.R plots
```

### Analysis settings

- **QC.** Create each object with `min.cells = 3` and `min.features = 200`.
  Retain cells with 200 < RNA counts < 40,000 and mitochondrial percentage
  below 10. Detected genes must exceed 200 and fall below 7,500 in control
  or 6,000 in NFIB OE.
- **Integration.** SCTransform v2 regresses mitochondrial percentage.
  Use 3,000 integration features, dimensions 1–30 and resolution 0.5.
  The optional `preprocess_seurat()` function retains the independent
  LogNormalize workflow. The integrated workflow starts from QC-filtered cells.
- **S4G.** Join RNA layers, normalize the query with a scale factor of 10,000,
  find transfer anchors using reference PCA dimensions 1–20 and fit a UMAP
  model on reference Harmony dimensions 1–20. MapQuery transfers
  `subtype_merge` to `predicted.celltype`. Both axes are reversed. The
  gray background shows reference cells and colors denote predicted subtypes.
  The hand-drawn outlines in the manuscript are outside the source script.
- **S4I.** Assign `group` from the condition and construct `batch_celltype`
  from the condition and predicted label. Pool ISC/IDC and KOC cells within
  each condition. Use Seurat AverageExpression on the RNA data layer.
  Append the original constant reference value of 0.001 per gene, compute
  row Z-scores across three columns and display only control and NFIB OE.
  The 17, 35 and 14 genes retain their original order. Missing genes generate
  a warning. These are predefined genes, with no differential testing in this step.

### Outputs

All files are saved under `results/NFIB_OE/`. Repeated runs use the same filenames.

| File | Contents |
| --- | --- |
| `organoid_nfib.rds` | Integrated two-condition query from raw mode |
| `mapped.rds` | Mapped query and reference coordinates used for S4G |
| `expression.rds` | Condition averages and scaled matrix used for S4I |
| `S4G_mapping.pdf` | Side-by-side organoid projections |
| `S4I_expression.pdf` | Three-block expression heatmap |
| `S4I_average.csv`, `S4I_scaled.csv` | RNA averages and displayed values in gene order |

### Source notes

The preprocessing and integration steps follow `10_organoid OE.R` (lines
8–159), restricted to the two conditions before integration. This can change
the embedding relative to an integration of all original libraries.
The figure workflow follows `orgnaoid_mapping.R` (lines 17–204 and 207–292).
It uses the final anchor-based mapping and combines the three consecutive
gene assignments into one ordered list. The original mapping script loads a
prepared query and does not document how that object was generated.
Use prepared mode when reproducing figures from the original saved query.

## AP_IRX2 OE

This module compares Control, IRX2, ATOH1/POU4F3 (AP) and
ATOH1/POU4F3/IRX2 (AP + IRX2). It uses the organoid UMAP for Figures
3I and 3J. No fetal projection is required. The scripts adapt the NFIB
preprocessing and scaling methods. The panel-specific code was developed
from the supplied figure images. Exact study inputs remain external.

### AP_IRX2 OE contents

| Script | Role |
| --- | --- |
| [01_preprocess.R](AP_IRX2_OE/analysis/01_preprocess.R) | Load and filter each library with the [sample manifest](AP_IRX2_OE/config/samples.tsv). |
| [02_integrate.R](AP_IRX2_OE/analysis/02_integrate.R) | Integrate all four conditions with SCTransform v2, cluster cells and compute UMAP. |
| [03_annotation.R](AP_IRX2_OE/analysis/03_annotation.R) | Apply reviewed labels and collect RNA marker values and UMAP coordinates. |
| [04_expression.R](AP_IRX2_OE/analysis/04_expression.R) | Average RNA by condition, scale heatmap values and optionally screen for upregulated genes. |
| [05_intersections.R](AP_IRX2_OE/analysis/05_intersections.R) | Compute all seven exclusive intersections and select the three highlighted blocks. |
| [06_enrichment.R](AP_IRX2_OE/analysis/06_enrichment.R) | Optionally calculate over-representation from a supplied gene universe and term annotations. |
| [run.R](AP_IRX2_OE/run.R) | Run a stage or redraw the four panels from saved results. |

### Run AP_IRX2 OE

Run from `Analysis_of_organoid/`. Use Seurat v5, sctransform, ggplot2,
ggrepel, scales and circlize. Store gene lists and enrichment inputs
under `data/AP_IRX2_OE/`. Results go to `results/AP_IRX2_OE/`.

**Figures 3I and 3J.** For the original embedding, supply a Seurat object
with `RNA`, `umap`, and metadata columns `condition` and `celltype`.
Use the four exact condition strings in the manifest and labels
`Org cell 1` through `Org cell 6` plus `Org HC`. The script uses normalized
RNA for MYO7A and MYO15A and normalizes counts if needed.

```bash
Rscript AP_IRX2_OE/run.R prepared data/AP_IRX2_OE/organoid_ap_irx2.rds
```

Alternatively, edit the manifest to match the actual Cell Ranger folders.
Each row is a library. Add rows for replicates with unique sample IDs.
The example uses one library per condition. Only Con2 and AP_IRX were
identified in the earlier organoid source. Verify folder names and QC
before running. The template applies the same 7,500-gene upper bound to
all four groups, with >200 genes, 200–40,000 RNA counts (exclusive)
and <10% mitochondrial reads. Integration uses 3,000 features, 30 PCs
and resolution 0.5, following the NFIB settings.

```bash
Rscript AP_IRX2_OE/run.R raw data/AP_IRX2_OE/1.CellRanger
```

This saves `integrated.rds`, `cluster_counts.csv` and `cluster_template.tsv`.
Review the clusters, fill the celltype column and save the completed table
as `data/AP_IRX2_OE/clusters.tsv`. The following command uses the saved
embedding and generates both panels. The original cluster assignments
and manually drawn outlines were unavailable.

```bash
Rscript AP_IRX2_OE/run.R prepared results/AP_IRX2_OE/integrated.rds data/AP_IRX2_OE/clusters.tsv
```

**Figure 3K.** Provide three plain-text lists with one matching gene symbol
per line and no header. The order below defines the membership bits.

| Bit | File | Gene set |
| --- | --- | --- |
| 1 | `scenic_positive.txt` | IRX2 SCENIC+ (+/+) target genes |
| 2 | `organoid_up.txt` | Genes upregulated with IRX2 in organoids |
| 3 | `hc_degs.txt` | In vivo hair-cell DEGs |

The default uses the supplied upregulated gene list. The optional
`screen_up()` helper compares AP + IRX2 with AP at cell level. It requires
explicit minimum detection, log fold-change and adjusted P thresholds.
The original contrast, cell selection and thresholds should be verified
before substituting this exploratory screen for the study list.

```bash
Rscript AP_IRX2_OE/run.R 3K
```

The three red boxes correspond to A (011), B (111) and C (110). Their
reference counts are 107, 28 and 14. The code computes counts from the
input sets. Each block uses alphabetical order unless `order.txt` supplies
the complete highlighted union in display order. Optional `labels.txt`
selects row labels without filtering the matrix.

The default averages RNA over all cells in each AP condition. Following
the NFIB template, scaling includes a constant 0.001 column that is hidden
after standardization. This scaling and the included cells are assumptions
for Figure 3K. To use original condition averages directly, supply a CSV
with gene symbols in column one and headers `ATOH1/POU4F3` and
`ATOH1/POU4F3/IRX2` for the next two columns.

```bash
Rscript AP_IRX2_OE/run.R 3K data/AP_IRX2_OE/averages.csv
```

**Figure 3L.** The preferred input is `enrichment.csv` with columns
`term`, `count`, `enrichment` and `p_value`. Supply raw P values and
match the [eight displayed terms](AP_IRX2_OE/config/terms.txt). Point size
shows gene count and color shows −log10(P).

```bash
Rscript AP_IRX2_OE/run.R 3L
```

If that CSV is absent, the optional analysis uses the union of A–C from
3K, `universe.txt` (one tested gene per line) and `term_genes.tsv`
(columns `term` and `gene`). It computes one-sided hypergeometric P
values, fold enrichment and BH-adjusted P values across all tested terms.
The original enrichment input, database and scoring method were unavailable.
This alternative may yield different values.

### AP_IRX2 OE outputs

| Files | Contents |
| --- | --- |
| `annotated.rds`, `umap.rds` | Annotated Seurat object and shared plot coordinates |
| `3I.pdf`, `3J.pdf` | Organoid annotations, marker expression and condition-specific views |
| `intersections.csv`, `membership.csv`, `highlighted.txt` | Exclusive counts, gene membership and highlighted union |
| `3K_average.csv`, `3K_scaled.csv`, `overlap.rds`, `3K.pdf` | Condition means, plotted values, saved inputs and intersection panel |
| `enrichment.csv`, `3L.pdf` | Enrichment results and selected-term plot |

Use `Rscript AP_IRX2_OE/run.R plots` to redraw all four panels from saved
outputs. The stages `3I` and `3J` also work individually after annotation.
