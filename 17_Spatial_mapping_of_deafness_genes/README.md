# Spatial mapping of deafness gene expression in the developing human cochlea

## Figure guide

[Analysis](analysis/) · [Sections](analysis/sections.csv) · [Figures](figures/) · [Run instructions](#run)

| Panel | Stage | Workflow | Product |
| --- | --- | --- | --- |
| 7B | 16 PCW | [Map scDRS scores](figures/7B/plot_spatial.R) | Spatial distribution of the combined deafness gene score |
| 7C | 16 PCW | [Plot enrichment](figures/7C/plot_enrichment.R) | Deafness gene sets by cell type |
| S11B | 10 PCW | [Map scDRS scores](figures/S11B/plot_spatial.R) | Spatial score map |
| S11D | 14 PCW | [Map scDRS scores](figures/S11D/plot_spatial.R) | Spatial score map |
| S11E | 10 and 14 PCW | [Plot enrichment](figures/S11E/plot_enrichment.R) | Separate enrichment plots for both stages |

## Contents

| File | Role | Source |
| --- | --- | --- |
| [01_score.py](analysis/01_score.py) | Select barcodes, score gene sets and test cell-type enrichment within each section | `4.计算score.py` and the identical code in `4.scDRS打分(py脚本).ipynb` |
| [coordinates.py](analysis/coordinates.py) | Export tissue and UMAP coordinates from the same subset used for scoring | `4.make_umap_coords.py` |
| [sections.csv](analysis/sections.csv) | List 6, 4 and 7 sections at 10, 14 and 16 PCW, respectively | `BLUE_SAMPLES` in the dot plot notebook |
| [spatial.R](figures/spatial.R) | Align scores by barcode, map tissue coordinates and optionally export a magnified view | `4.score可视化umap.ipynb` |
| [enrichment.R](figures/enrichment.R) | Apply the original cell-type and trait order and render enrichment plots | `4.score可视化气泡图.ipynb` |

## Inputs

Use this folder as the working directory. Input data are external to this code package.

| Path | Required contents |
| --- | --- |
| `data/qs_to_h5ad_map.csv` | One row per section with columns `qs` and `h5ad`. Omit the .h5ad extension in the second column. |
| `data/<qs>_barcodes.tsv` | One barcode per line without a header |
| `data/<h5ad>.h5ad` | Expression matrix with gene symbols, unique observation IDs, `obsm["spatial"]` and optional `obsm["X_pca"]`. Required observation fields are `means_subtype_rename`, `total_counts` and `n_genes_by_counts`. |
| `data/all_HL_genes_scDRS_filter.txt` | Original scDRS gene-set file with trait names and gene lists |
| `result/scDRS_meta_analysis_R.csv` | External timepoint-level table required for 7C and S11E only |

**Meta-analysis boundary.** The scoring script generates section-level group statistics. The original dot plot notebook reads an existing meta-analysis table. Its aggregation code and Stouffer weighting scheme were absent from the source files. Supply the original CSV with one row per `timepoint` (10W, 14W or 16W), `celltype` and `trait`, plus `frac_fdr` and `p_stouffer_enrich`. The notebook describes the ratio as the timepoint mean of section-level `n_fdr_0.05 / n_cell`.

## Run

### 1. Prepare the environment

The Python versions in [requirements.txt](requirements.txt) were tested with Python 3.12 on synthetic data. The R scripts use ggplot2 and scales.

```bash
python -m pip install -r requirements.txt
Rscript -e 'install.packages(c("ggplot2", "scales"), repos="https://cloud.r-project.org")'
```

### 2. Score sections

Run a single section or the full section list.

```bash
python analysis/01_score.py --qs W10_1L
# Alternatively, process all 17 sections.
python analysis/01_score.py --qs all
```

The analysis requires over 50% barcode overlap. The embedding uses 15 neighbors and the existing PCA when available. Tissue maps use the original spatial coordinates. Counts are normalized to 10,000 per spot and log-transformed. The combined set is the union of all genes with unit weights. Individual traits retain their original weights. Scoring uses 1,000 matched controls, `mean_var` matching and `vs` weighting. Sets without detected genes or usable scores are skipped. Group tests require complete normalized scores.

The original two sequential scDRS preprocessing calls are preserved. In scDRS 1.0.2 the second call with `adj_prop` resets the stored preprocessing parameters. For sparse input this can replace the earlier implicit covariate adjustment. Verify this behavior before interpreting the results as jointly adjusted.

Each `result/<qs>/` contains `coords.csv`, `scDRS_norm_score.csv`, `scDRS_scores.pkl`, `scDRS_group_stats.csv` and `scDRS_group_stats.pkl`. Optional `--quick` runs use at most 300 spots per cell type and 50 controls, with separate output under `result/<qs>_quick/`.

### 3. Plot tissue sections

The notebook uses W10_1L. The 14 and 16 PCW section IDs below are examples from the sample list. Replace them with the manuscript section IDs.

```bash
Rscript figures/S11B/plot_spatial.R W10_1L
Rscript figures/S11D/plot_spatial.R W14_2L_S1
Rscript figures/7B/plot_spatial.R W16_1L
```

Each script writes PDF and PNG files under the section directory. The combined score is displayed from −5 to 5, with high scores drawn last and Bone spots overlaid in gray-blue. To add a white rectangle and a separate zoom PDF, append four numeric arguments in the order `xmin xmax ymin ymax` using the units of `coords.csv`. The original crop bounds and scale-bar calibration were unavailable.

### 4. Plot timepoint enrichment

With the original meta-analysis CSV in place, run both commands.

```bash
Rscript figures/7C/plot_enrichment.R
Rscript figures/S11E/plot_enrichment.R
```

The scripts export PDF and PNG files under `result/` for 7C at 16 PCW and S11E at 10 and 14 PCW. Dot size encodes −log₂(p), color encodes the cell ratio from 0 to 0.02 and black outlines mark p < 0.05. Bone is excluded. Input keys must match the notebook spelling, including `autosomal.recessiv.nonsyndromic`. The plots retain the original trait identifiers. Manuscript sidebars and final panel assembly are separate layout steps.
