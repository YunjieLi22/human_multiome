# MultiVI analysis of supporting cell and hair cell development in the human cochlea

[Figure guide](#figure-guide) · [Inputs](#inputs) · [Run](#run) · [Marker review](#marker-review) · [Analysis settings](#analysis-settings)

This workflow starts with the paired RNA and ATAC measurements from the REH snMultiome-seq object. It groups SDC and MSDC nuclei as **dc** and HC nuclei as **hc**. Lowercase `dc` denotes the starting population. Uppercase `DC` denotes the final Deiters’ cell subtype.

## Figure guide

| Panels | Script | Analysis and output |
| --- | --- | --- |
| 4B, S5A | [Plot UMAPs](figures/4B_S5A/plot_umap.R) | Split the final MultiVI embedding by stage and label all subtypes on the pooled embedding |
| 4D, S5D–E | [Compare markers](analysis/01_markers.R) and [plot volcanoes](figures/4D_S5D-E/plot_volcano.R) | Early progenitors, supporting cells and hair cells |
| 4E | [Plot four gene sets](figures/4E/plot_sets.R) | Expression and percentage of expressing cells in six groups |
| 4F–G | [Run chromVAR](analysis/02_chromvar.R) and [plot paired heatmaps](figures/4F-G/plot_tf.R) | TF expression and motif deviation in early progenitors and pooled hair cells |
| S5B | [Plot SOX2](figures/S5B/plot_sox2.R) | RNA expression and chromVAR motif deviation on the joint UMAP |
| S5C | [Run CytoTRACE 2](analysis/03_cytotrace.R) and [plot potency](figures/S5C/plot_potency.R) | Potency scores on the joint UMAP and by final subtype |

All ten panels are exported individually as PDFs under `results/figures/`.

## Workflow

| Round | 10–11 PCW | 14 PCW | 16–17 PCW | Result |
| --- | --- | --- | --- | --- |
| 1. Separate populations | dc_11, hc_11 | dc_14, hc_14 | dc_16, hc_16 | Batch-corrected clusters and reviewed `newtype` labels |
| 2. Combine dc and hc within stage | dchc_11 | dchc_14 | dchc_16 | Three stage-specific objects with `newtype` |
| 3. Combine all stages | dchc_11 | dchc_14 | dchc_16 | One `dchc_all` object with marker-reviewed `newtype_final` |

PCW 16 and 17 enter the same stage **before the first fit**. The original age and batch fields are preserved. Each round refits MultiVI on the paired counts of the selected nuclei. Cell barcodes carry the reviewed annotations between rounds. The three stage objects are saved separately. Their cells share a feature space in the original REH object, so the next round reconstructs the combined matrix by barcode.

## Inputs

Use `Analysis_of_dchc/` as the working directory. Place the multiome output from the preceding REH analysis at `data/reh_multiome_final.rds`. It must contain paired RNA and ATAC count matrices, hg38 peak ranges, unique cell names and the metadata fields `subtype_merge`, `age` and `batch`. The workflow uses normalized RNA when available and runs NormalizeData when that layer is absent.

| Chemistry | Values in batch |
| --- | --- |
| v3 | pcw11, pcw14, pcw16 |
| v4 | pcw11_2, pcw11_3, pcw14_2, pcw14_3, pcw14_4, pcw16_2, pcw16_3, pcw17_1, pcw17_2 |

[prepare.py](multiVI/prepare.py) uses the mapping in the model notebook. An unknown batch stops the run. Check the original sample sheet before extending this mapping. Inspect `results/input_counts.csv` for missing populations. Empty subsets are skipped and a single-chemistry run cannot estimate a v3/v4 contrast.

### Software

- Python 3.12 with the [tested package versions](requirements.txt). The original notebooks specify scvi-tools 1.5.1. Install PyTorch for the target hardware.
- R with Seurat v5, Signac, Matrix and a Leiden backend supported by the installed Seurat version for algorithm 4.
- Motif analysis uses JASPAR2022, TFBSTools, BSgenome.Hsapiens.UCSC.hg38, GenomeInfoDb, GenomicRanges, chromVAR, future and BiocParallel.
- Potency analysis and figures use CytoTRACE2, ggplot2, ggrepel, ComplexHeatmap, circlize, scales, viridisLite and RColorBrewer.

## Run

### 1. Extract and cluster each population within each stage

```bash
python -m pip install -r requirements.txt
Rscript preprocessing/01_extract.R
python multiVI/run.py lineage
Rscript clustering/01_cluster.R lineage
```

Review each populated subset as described under [Marker review](#marker-review). Save a reviewed table per subset before proceeding.

### 2. Integrate dc and hc within each stage

```bash
Rscript clustering/02_apply_labels.R lineage
python multiVI/run.py stage
Rscript clustering/01_cluster.R stage
```

The stage templates inherit `newtype`. For dchc_16, the source rules reassign IPhC_IBC cells from SDC to PC_DC_Pro and PC_DC or PC_DC_Pro cells from MSDC to IPhC_IBC_Pro. To refine a stage, save a reviewed copy of its template. Otherwise the stage template is used directly.

### 3. Integrate all three stages and finalize cell types

```bash
Rscript clustering/02_apply_labels.R stage
python multiVI/run.py all
Rscript clustering/01_cluster.R all
Rscript clustering/review_domains.R
```

Review the joint cluster markers, fill in `newtype_final` and save `results/review/dchc_all.csv`. Then run the final assignment.

```bash
Rscript clustering/02_apply_labels.R all
```

This writes `results/dchc_all.rds` and `results/final_annotations.csv`. Downstream scripts use the final identities. A matching, previously curated object may be placed directly at this path if it already contains the same assays, stage codes, final labels and `umap` reduction.

### 4. Run downstream analyses and plot the panels

```bash
Rscript analysis/01_markers.R
Rscript analysis/02_chromvar.R
Rscript analysis/03_cytotrace.R

Rscript figures/4B_S5A/plot_umap.R
Rscript figures/4D_S5D-E/plot_volcano.R
Rscript figures/4E/plot_sets.R
Rscript figures/4F-G/plot_tf.R
Rscript figures/S5B/plot_sox2.R
Rscript figures/S5C/plot_potency.R
```

## Marker review

[Clustering](clustering/01_cluster.R) exports positive markers under `results/markers/`, the Seurat object at `results/multiVI/<run>/clustered.rds` and one row per nucleus in `results/review/<run>_template.csv`. Review the RNA markers and embedding in the corresponding object. Save the table as `results/review/<run>.csv`, retaining the barcode and cluster columns. For example, copy `dc_11_template.csv` to `dc_11.csv` and complete the newtype column. Checkpoint files with the template suffix are regenerated during clustering.

- **Lineage**. Fill in `newtype` for every cell. The [historical cluster rules](clustering/source_rules.R) provide hints where original mappings exist. These cluster IDs can change after refitting. The source has no complete hc_11 mapping. Use the reviewed labels for this subset.
- **Stage**. Check the transferred labels. The optional replacement table must cover the entire stage.
- **All stages**. Compare the pooled markers with [within-domain markers](clustering/review_domains.R) and the inherited labels. The latter script compares joint clusters within PC_DC and IPhC_IBC when multiple clusters are present. The original clusters2 and domain subcluster IDs were not defined in full. Historical assignments are offered only if those fields exist. The supplied files do not contain a complete barcode-level record of manual corrections.

The final internal labels are `Lateral_Pro`, `OPC`, `DC`, `OHC`, `intermediate_OHC`, `Medial_Pro`, `IPhC_IBC`, `IPC`, `IHC` and `intermediate_IHC`. The display aliases OPC → PC, IPhC_IBC → IBC and IPC → IPhC follow the figure colors. Verify these three aliases in [style.R](figures/style.R) against the original annotation key.

## Analysis settings

- **[Count export](preprocessing/export.R)** uses the parent object's common feature space. It assumes the ATAC matrix was already quantified on shared peaks. It keeps peaks detected in at least 10 nuclei for dc_11, then ranks peaks by detection and retains up to 50,000 per fit. The full parent ATAC assay is retained for chromVAR.
- **[MultiVI](multiVI/run.py)** uses seed 0 and the original training defaults. In the first two rounds the batch key is chemistry, with age as a covariate when it varies. The pooled fit uses the three-stage key and chemistry as a covariate. This adapts the two notebook configurations to the requested integration order. The joint Scanpy UMAP uses min_dist 0.2.
- **[Clustering settings](clustering/settings.csv)** expose the dimensions, neighborhood size, resolution and algorithm per run. dc_11, dchc_16 and dchc_all follow the explicit MultiVI blocks. For the other subsets, the nearest matching MultiVI settings are combined with available stage resolutions from the earlier WNN code. These are starting settings for review. The hc_11 resolution of 0.25 follows the pooled HC block.
- **Markers**. FindAllMarkers uses positive markers, min.pct 0.25 and logfc.threshold 0.25. For the three volcanoes, FindMarkers uses logfc.threshold 0.25. The filtered tables require adjusted P < 0.05 and absolute log2 fold change > 0.58. Ranking uses signed fold change times the expressing fraction on the higher-expression side. The volcanoes use all tested genes. Figure4.R uses raw P for positive highlights and adjusted P for negative highlights. Both are retained, with adjusted P on the vertical axis.

| Panel | Negative side | Positive side | Stage |
| --- | --- | --- | --- |
| 4D | Lateral Pro | Medial Pro | 10–11 PCW |
| S5D | PC/DC | IPhC/IBC | All |
| S5E | OHC | IHC | All |

- **4E**. [Four ordered lists](figures/4E/genes.R) were selected from repeated genes1 and genes2 assignments in Figure4.R using the supplied panel. The two progenitor groups use only 10–11 PCW. The other four groups pool stages. Intermediate hair cells are excluded from mature hair cell contrasts.
- **4F–G and S5B**. The workflow uses JASPAR2022 vertebrate CORE motifs and hg38. For each two-group heatmap, the source appends a 0.001 reference before row scaling and removes it for display. The selected 4G regulators follow the panel, omitting POU4F1 from the longer candidate list. SOX2 is matched by motif name in the generated lookup.
- **S5C**. CytoTRACE 2 uses human RNA counts and seed 1234 on the full final object. The display uses joint coordinates and a subtype boxplot of potency scores.

## Source files

The workflow consolidates `04_clustering_of_dchc.R`, `multiVI_preprocess.ipynb`, `multiVI_model.ipynb` and `Figure4.R`. Shared scripts replace repeated interactive assignments. The review tables preserve manual annotation decisions across runs.
