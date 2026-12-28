# ArchR analysis of chromatin accessibility in the developing human cochlea

## Figure guide

[Figure index](../README.md) · [Run the analysis](#run-the-analysis) · [Source guide](SOURCE_MAP.tsv)

The two datasets have independent ArchR projects, peak sets and peak-to-gene
(P2G) links. In each project, we first retain candidate cis-regulatory elements
(cCREs) with reproducible accessibility. We then intersect these cCREs with
P2G links, summarize linked peaks and genes, and test the linked cCREs for
transcription factor (TF) motif enrichment.

| Panels | Dataset | Workflow | Products |
| --- | --- | --- | --- |
| 1F | Main cell types | [Plot P2G links](maintype/figures/1F.R) | Paired accessibility and integrated gene expression heatmaps for the same links |
| 1G | Main cell types | [Plot linked features](maintype/figures/1G.R) | Accessibility of linked cCREs and expression of their target genes |
| 1H | Main cell types | [Plot enriched motifs](maintype/figures/1H.R) | Cell- and group-specific CIS-BP motifs |
| S1F | Main cell types | [Plot all retained cCREs](maintype/figures/S1F.R) | Accessibility before P2G selection |
| 3A | REH | [Plot linked features](reh/figures/3A.R) | Accessibility of linked epithelial cCREs and expression of their target genes |
| 3B | REH | [Plot enriched motifs](reh/figures/3B.R) | Epithelial subtype motif enrichment |
| S4A | REH | [Plot all retained cCREs](reh/figures/S4A.R) | Accessibility before P2G selection, with cCREs in rows |

## Datasets

| Setting | [maintype](maintype/settings.R) | [reh](reh/settings.R) |
| --- | --- | --- |
| Population | 11 main cell types | 15 subtypes from roof epithelium, floor epithelium and hair cells |
| Seurat object | `all_combine.rds` | `reh_combine_new.rds` |
| Seurat label → ArchR field | `maintype_final` → `maintype` | `subtype_merge` → `subtype` |
| Sample and age metadata | `multiome_metadata.csv`, cell IDs in column 1 | Seurat metadata |
| Pseudobulk unit | `individual` from metadata column `sample` | ArchR `Sample` from the fragment library |
| Output | `results/maintype/` | `results/reh/` |

The REH object supplies the reviewed cell IDs and labels. Both datasets
use the metadata fields `sample` and `new_age`. The two pseudobulk units
follow the source script. Multiple libraries may represent one individual.

## Contents

The numbered directories follow the organization of
[NHPABC/snATAC](https://github.com/3DC-STAR-Anthony/NHPABC/tree/main/snATAC).
Shared functions use the dataset settings above. The figure entry points
are grouped by dataset.

| Directory | Stage in [run.R](run.R) | Analysis |
| --- | --- | --- |
| 01.ArchR_project | [fragments](01.ArchR_project/01_fragments.R) | Select barcodes, sort fragments, compress with BGZF and index with Tabix. |
| 01.ArchR_project | [project](01.ArchR_project/02_project.R) | Build Arrow files, run iterative LSI, clustering and UMAP, calculate imputation weights and attach annotations. |
| 02.Peaks_and_P2G | [peaks](02.Peaks_and_P2G/01_peaks.R) | Generate group coverages, call reproducible peaks and add PeakMatrix. |
| 02.Peaks_and_P2G | [p2g](02.Peaks_and_P2G/02_p2g.R) | Calculate co-accessibility, integrate RNA and add P2G links to the full project. |
| 03.Cell_type_specific_cCREs | [bulk](03.Cell_type_specific_cCREs/01_pseudobulk.R) | Calculate sample-level counts per million (CPM), support counts and mean CPM by cell type. |
| 03.Cell_type_specific_cCREs | [select](03.Cell_type_specific_cCREs/02_select.R) | Screen cCREs, standardize accessibility and order by dominant cell type and peak type. |
| 04.Linked_cCREs_and_genes | [intersect](04.Linked_cCREs_and_genes/01_intersect.R) | Intersect supported cCREs with P2G pairs and preserve ArchR link metadata. |
| 04.Linked_cCREs_and_genes | [expression](04.Linked_cCREs_and_genes/02_expression.R) | Summarize integrated expression of linked genes and order genes within each dominant cell type. |
| 05.Motif_enrichment | [motifs](05.Motif_enrichment/01_annotations.R) | Add chromVAR background peaks, CIS-BP annotations and deviations. |
| 05.Motif_enrichment | [enrich](05.Motif_enrichment/02_enrichment.R) | Test linked cCREs against matched background peaks and classify enriched TFs. |
| 06.Figures | [figures](06.Figures/heatmaps.R) | Render manuscript panels from the saved project and matrices. |

## Working directory

Use R 4.1 or later with ArchR, Seurat v5, Signac, BSgenome.Hsapiens.UCSC.hg38,
GenomicRanges, SummarizedExperiment, S4Vectors, Matrix, data.table, R.utils,
Rsamtools, dplyr, chromVAR, chromVARmotifs, motifmatchr, ComplexHeatmap and
circlize. Use a compatible ArchR installation with its hg38 and motif resources.

Run commands from `Analysis_of_ArchR/`. Place the two RDS files, the main
metadata CSV and the 19 fragment files listed in [fragments.tsv](01.ArchR_project/fragments.tsv)
in `data/`. Alternatively, pass the input directory as the third argument.
Seurat cell IDs must use `library#barcode`. The fourth fragment column
contains the original barcode. Verify the matched counts in each output
`fragments.tsv` before building the project.

### Run the analysis

```bash
Rscript run.R maintype all data
Rscript run.R reh all data
```

The REH branch uses the processed main fragments when their manifest
exists. It can also start from the original fragments independently.
Use a fresh output directory for a new build. To resume, run the required
stage against the existing project. Keep the Arrow files and the project's
`Peak2GeneLinks/` files in place.

To run one dataset step by step, set `dataset` to `maintype` or `reh`.

```bash
set -e
dataset=maintype
for step in fragments project peaks p2g bulk select intersect expression motifs enrich
do
  Rscript run.R "$dataset" "$step" data
done
Rscript run.R "$dataset" figures
```

Use `analysis` to run all ten analysis stages without plotting. A panel
ID renders one figure from its saved inputs.

```bash
Rscript run.R maintype 1F
Rscript run.R maintype 1G
Rscript run.R maintype 1H
Rscript run.R maintype S1F
Rscript run.R reh 3A
Rscript run.R reh 3B
Rscript run.R reh S4A
```

## Analysis settings

- **Project.** Use hg38, seed 1, 16 threads, minimum TSS enrichment 4
  and minimum 500 fragments. The optional main-type doublet filter runs
  only when doublet scores are present. Reproducible peaks use Tiles
  with `cutOff = 0.05`.
- **cCREs.** Keep pseudobulks with at least 10 cells and nonzero total
  counts. Average CPM across valid units with equal weight. Retain a peak
  if CPM exceeds 4 in at least four units of any one cell type. Compute
  row Z-scores of log2(mean CPM + 1) across types. The first maximum in
  the configured order defines the dominant type. This is a support
  filter and maximum assignment, without a differential-accessibility test.
- **P2G.** Co-accessibility uses a 0.5 cutoff. Retrieve P2G pairs at
  correlation ≥ 0.25 with the installed ArchR FDR and variance defaults.
  Match the P2G peak coordinates to the supported cCREs. Preserve every
  retained pair, including repeated peaks or genes. Figure 1F uses these
  pairs in a local project copy, with `nPlot = 40000`. The original
  pre-intersection plot with ArchR defaults is available separately via
  `Rscript run.R maintype 1F_original`.
- **Linked features.** Figures 1G and 3A summarize unique linked cCREs
  and genes independently. Gene values are cell-type means from
  `GeneIntegrationMatrix`. Standardize across types, assign each gene
  to its maximum and cluster within that group using Euclidean distance
  and complete linkage. Read individual pairs from `linked_pairs.csv`.
  Feature columns in the two heatmaps are independently ordered.
- **Motifs.** Use the linked cCREs with finite accessibility Z-scores.
  The source splits peaks by ArchR peak-set `Group`. The separately
  recorded `dominant` field controls heatmap order. Use CIS-BP matches,
  chromVAR background peaks and `customEnrichment`. Keep adjusted
  P ≤ 0.05 and enrichment > 1. Collapse motif suffixes by TF and retain
  maximum enrichment and maximum −log10 adjusted P within each group.
  A TF enriched in one group is cell-specific. For multiple groups, a
  ratio of at least 3 between the two highest −log10 adjusted P values
  defines group specificity. The remaining TFs are common.
- **Optional annotations.** The `jaspar` stage retains the source choices
  JASPAR2022 for maintype and JASPAR2020 for REH. Verify support in the
  installed ArchR release before using this stage. Neither motif panel
  requires it.

## Outputs and manuscript checks

| Output within each dataset | Contents |
| --- | --- |
| `project/`, `coaccessibility.rds` | Saved ArchR project and co-accessibility loops |
| `pseudobulk.rds`, `support.csv`, `filtered_cpm.rds` | Mean CPM, sample support and selected CPM matrix |
| `all_ccres.csv`, `all_ccres.rds` | Ordered full cCRE annotations and accessibility |
| `linked_pairs.csv`, `linked_pairs.rds` | Peak–gene pairs and ArchR indices |
| `linked_ccres.csv`, `linked_ccres.rds` | Linked cCRE annotations and accessibility |
| `linked_genes.csv`, `linked_genes.rds` | Linked gene expression Z-scores and dominant cell types |
| `motif_tests.csv`, `tf_classes.csv`, `motifs.rds` | Raw tests, TF classes and enrichment matrices |
| `counts.csv`, `figures/*.pdf` | Observed counts and individual panels |

Compare `counts.csv` with the supplied figures. Counts are calculated
from the data. Constant features with non-finite Z-scores are omitted
from plots, so the file distinguishes linked and plotted features.

| Dataset | Full cCREs | Linked cCREs | P2G links | Linked genes |
| --- | ---: | ---: | ---: | ---: |
| maintype | 240,711 | 68,080 | 120,189 | 13,574 |
| reh | 244,928 | 61,281 | — | 13,533 |

The REH source ends after CPM filtering. The downstream REH scripts
reuse the main-type analysis with the REH labels, order and palette.
The expression color limits follow the supplied panels (±2 for main
types and ±5 for REH). The original optional exclusion of 32 cells
requires the missing `cells1` list and is disabled by default.

Run `Rscript tests/smoke.R` for synthetic checks of filtering, TF
classification and the six matrix-based panels. Figure 1F needs the
ArchR project and its saved group matrices.
