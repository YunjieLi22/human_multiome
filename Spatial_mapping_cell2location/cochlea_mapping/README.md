# Cell-type mapping in cochlear Stereo-seq data

## Figure guide

[Figure index](../README.md) · [Spatial mapping](run_mapping.py) · [Run instructions](#run) · [Outputs](#outputs)

[run_mapping.py](run_mapping.py) estimates cell-type expression signatures
from a single-nucleus RNA reference using negative binomial regression.
It then uses cell2location to estimate the abundance of each reference cell
type at each Stereo-seq location. These estimates support the spatial
annotations in the following manuscript panels.

| Panels | Workflow | Products |
| --- | --- | --- |
| 1E, 2B, S2B | Map reference cell types to cochlear Stereo-seq sections | Spatial cell-type annotations for the overview panels |
| 5D-F, S7D, S7E | Map fibroblast subtypes using the corresponding reference labels | Spatial distributions of fibroblast subtypes |
| S8D, S8I, S8N | Apply the same mapping workflow to the sections shown in each panel | Spatial annotations for the three supplementary views |
| 6A-D | Use the mapped cell types to identify the SV (A), RMC (B), Floor (C) and SGN (D) niches | Cell-type annotations for the spatial views of each niche |
| S9A | Map cell types across the 10, 14 and 16 PCW sections | Spatial cell-type maps across developmental stages |
| 7A, 7B | Map the reference populations shown in Figure 7 | Spatial annotations for panels A and B |
| 11A, 11C | Map the reference populations shown in Figure 11 | Spatial annotations for panels A and C |

Each run uses one annotation level defined by the reference
`obs["celltype"]` column. Use the appropriate reference labels for broad
cell types or finer subtypes. The script exports posterior abundance
estimates. Assigning a single label to each location and rendering the
manuscript panels are downstream steps. For Figure 6A-D, the signaling
role scatter plots are generated separately with CellChat.

## Contents

[run_mapping.py](run_mapping.py) contains four main functions.

| Function | Role |
| --- | --- |
| `prepare_reference()` | Select reference batches, validate counts and filter genes. |
| `prepare_spatial()` | Validate spatial counts, store mitochondrial counts and align shared genes. |
| `estimate_signatures()` | Fit the reference regression model using sample and cell-type labels. |
| `map_locations()` | Fit the spatial model and export posterior estimates for each location. |

## Working directory

Run the commands below from the directory containing `run_mapping.py`.
The examples use the default H5AD filenames in that directory. Supply
`--reference` and `--spatial` to use files stored elsewhere.

### Environment

Use the project's `requirements.txt` if available. The script records the
installed versions of cell2location, scvi-tools, torch, pyro-ppl, scanpy,
anndata, numpy, pandas, scipy and matplotlib in `run.json`.

```bash
python -m pip install -r requirements.txt
python -m pip check
python -m pip freeze > environment-resolved.txt
```

See the [package release](https://pypi.org/project/cell2location/0.1.4/)
and [cell2location tutorial](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html).
Full-batch training and posterior sampling can require substantial GPU memory.
Both inputs are loaded into memory before training.

### Inputs

Both H5AD files must contain raw nonnegative integer counts in `.X`.
Gene symbols must be unique and use the same spelling and case across inputs.

| Default file | Required annotations |
| --- | --- |
| `sn_reference.h5ad` | `obs["batch"]` selects reference cells, `obs["sample"]` models sample effects, `obs["celltype"]` defines signatures, and `var["x"]` supplies gene symbols. |
| `stereodata.h5ad` | `var_names` contains gene symbols. Each observation represents a spatial location. |

### Run

Set `BATCH` to an exact value from the reference batch column. Repeat
`--batch` for additional batches. Use a new output directory for each command.
The check runs gene filtering and validates input structure without fitting
either model. Review the cell counts and number of shared genes before training.

```bash
BATCH="REPLACE_WITH_REFERENCE_BATCH"
python run_mapping.py --reference sn_reference.h5ad --spatial stereodata.h5ad \
  --batch "$BATCH" --out results/check --check-only

python run_mapping.py --reference sn_reference.h5ad --spatial stereodata.h5ad \
  --batch "$BATCH" --out results/mapping
```

## Analysis settings

- Exclude the 11 erythrocyte-associated genes listed in `RBC_GENES` from both inputs.
- Apply reference gene filtering with cell count cutoff 5, cell percentage
  cutoff 0.03 and nonzero mean cutoff 1.12.
- Retain spatial mitochondrial counts in `obsm["MT"]` with names in
  `uns["mt_gene_names"]`. Exclude symbols starting with `MT-` from mapping.
  Align both matrices on the sorted intersection of genes.
- Train each model for up to 3,000 epochs. Use all spatial locations in one
  batch without downsampling, with `N_cells_per_location=1.3` and `detection_alpha=20`.
- Draw 1,000 posterior samples per model. Use a reference sampling batch size
  of 2,500 and all locations for spatial sampling.
- The default scvi-tools seed is `0`. Override it with `--seed`.

## Outputs

Paths are relative to `--out`. A successful `--check-only` run writes
`run.json` and the reference filtering diagnostic. Training adds the models,
posterior estimates and other plots.

| Path | Contents |
| --- | --- |
| `run.json` | Input basenames, selected batches, settings, dimensions and runtime versions. This file is written before training. |
| `reference/reference_filter_genes.pdf` | Reference filtering diagnostic. |
| `reference/` | Regression model, training and QC plots, and `sc_ref_all_celltype.h5ad` with posterior signatures after fitting. |
| `cell2location/cell2location_map/_0/` | Fitted spatial model. |
| `cell2location/cell2location_map/spatial_train_plot.pdf` | Spatial training history after the first 1,000 epochs. |
| `cell2location/cell2location_map/sp_vis_0.h5ad` | Spatial posterior estimates for the single split. |
| `cell2location/cell2location_map/sp_adata_join.h5ad` | The same spatial results saved under the filename used for downstream analyses. |

## Method citation

Kleshchevnikov et al. (2022). [Cell2location maps fine-grained cell types in spatial transcriptomics](https://doi.org/10.1038/s41587-021-01139-4). Nature Biotechnology.
