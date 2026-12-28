# SCENIC+ analysis and direct TF-region-gene networks

## Figure guide

[Figure index](../README.md) · [Workflow notebook](workflow.ipynb) · [Network script](GRN/scenicplus_network.py) · [Source guide](SOURCE_MAP.tsv)

| Panels | Workflow | Products |
| --- | --- | --- |
| 3C | [Pooled eRegulon activity](figures/3C/plot.py) | 56 direct positive eRegulons across 15 epithelial subtypes |
| 3D | [Direct HC network](GRN/scenicplus_network.py) | TF–region–gene network and supporting tables |
| S4C | [Direct MSDC and OSC/HeC networks](GRN/scenicplus_network.py) | Subtype networks using the selected factors |
| S4D | [MC-associated factors](figures/S4D/plot.py) | Activity across subtypes at 14 and 16–17 PCW |
| S4E | [ISC/IDC-associated factors](figures/S4E/plot.py) | Activity across subtypes at 10–11, 14 and 16–17 PCW |

## Contents

| Folder | Role |
| --- | --- |
| [preparation](preparation/export.R) | Export paired RNA and ATAC counts, cell annotations and consensus peaks from Seurat. |
| [config](config/datasets.json) | Set dataset names, annotation keys, topic counts and subtype order. The [Snakemake template](config/scenicplus.yaml) comes from the notebook output. |
| [analysis](analysis/) | Normalize RNA, fit pycisTopic models, identify candidate regions, run SCENIC+ and optionally calculate regulon specificity. |
| [figures](figures/common.py) | Prepare direct eRegulon activity matrices and generate the three dot plots. |
| [GRN](GRN/scenicplus_network.py) | Select direct relationships and draw regulatory networks from fitted MuData. |

## Working directory

Run commands from `Analysis_of_SCENICplus/`. The four original notebooks
share one parameterized implementation. After the R export, run either
[workflow.ipynb](workflow.ipynb) or the commands below. Each dataset writes
to a separate `work/<dataset>/` directory. Existing fitted objects can go
directly to [Figure generation](#figure-generation).

### Inputs and software

Use Seurat v5, Signac, SingleCellExperiment, zellkonverter, rtracklayer
and jsonlite for export. The paired objects need cell IDs shared across
both count matrices and metadata fields `orig.ident`, `batch`, `age` and
`new_age`, plus the fields in the table. RDS paths below are examples.

| Dataset | Seurat object | Additional metadata | MALLET topic grid | Selected |
| --- | --- | --- | --- | --- |
| all | reh | subtype, maintype_final | 10, 20, 30, 40, 50 | 30 |
| 10_11 | reh_11 | subtype_merge, maintype_final | 20, 30, 40 | 30 |
| 14 | reh_14 | subtype_merge, subtype_final, maintype_new | 10, 20, 30, 40 | 30 |
| 16_17 | reh_16_17 | subtype_merge, subtype_final, maintype_new | 10, 20, 30, 40, 50 | 40 |

Use a SCENIC+ environment with the `scenicplus` and `snakemake` commands,
pycisTopic, Scanpy, AnnData, MuData, PyYAML, NumPy, pandas, plotnine,
Matplotlib and openpyxl. MALLET requires Java. Provide matching human
cisTarget rankings, DEM scores and motif annotations for the reference
assembly. The notebook template specifies `v10nr_clust`. The inputs,
database files and final run-specific YAML files were outside the uploads.

### 1. Prepare paired inputs

```bash
Rscript preparation/export.R all data/reh.rds
Rscript preparation/export.R 10_11 data/reh_11_new.rds
Rscript preparation/export.R 14 data/reh_14.rds
Rscript preparation/export.R 16_17 data/reh_16_17.rds
```

Each run writes RNA and ATAC H5AD files with counts in `.X` and a consensus
BED. The pooled BED includes chromosomes 1–22, X and Y. The age-specific
BEDs retain the original chromosome sets. The next step uses the ATAC
matrix for its region sets. The consensus BED is a separate export.

### 2. Fit topics and identify candidate regions

```bash
set -e
MALLET=/path/to/mallet/bin/mallet
for dataset in all 10_11 14 16_17
do
  python analysis/topics.py "$dataset" --mallet "$MALLET"
done
```

[topics.py](analysis/topics.py) preserves raw RNA, normalizes to 10,000
counts per cell and applies log1p. MALLET uses 16 CPUs, 500 iterations,
seed 555, alpha 50 and eta 0.1. The source memory setting is 200G.
Set `MALLET_MEMORY` before running to override it.

The selected model supplies Otsu and top-3,000 region sets. Li binarization
supports cell-topic annotation. Differential accessibility uses adjusted
P ≤ 0.05 and a log2 fold-change threshold of log2(1.5). The outputs include
`rna_log.h5ad`, `cisTopicObject.pkl`, model and annotation files, and BEDs
in `region_sets/{Topics_otsu,Topics_top_3k,DARs_cell_type}/`.

### 3. Run SCENIC+

The notebooks initialize Snakemake and later load a fitted object. The
[runner](analysis/run_scenicplus.py) connects these steps using the saved
template and the paths supplied below. Confirm the installed SCENIC+
workflow accepts those settings. Replace the three example resource paths.

```bash
set -e
run_scenicplus() {
  python analysis/run_scenicplus.py "$@" \
    --ctx db/rankings.feather --dem db/scores.feather \
    --annotations db/motifs.tbl --cores 40
}
for dataset in all 10_11 14 16_17
do
  run_scenicplus "$dataset" --dry-run
done
```

Inspect the planned jobs and `work/<dataset>/scplus_pipeline/Snakemake/config/resolved.yaml`.
Then run the following loop in the same shell.

```bash
for dataset in all 10_11 14 16_17
do
  run_scenicplus "$dataset"
done
```

Each run should produce `work/<dataset>/scplus_pipeline/Snakemake/scplusmdata.h5mu`.
To export specificity scores separately, run `python analysis/rss.py all`
or supply an age key. The age-specific version uses `subtype_merge` to
match the R export. The dot plots use AUC values directly.

## Figure generation

```bash
python figures/3C/plot.py
python figures/S4D/plot.py
python figures/S4E/plot.py
```

Each command accepts `--work` and `--output` to change the base directories.
Each `results/<panel>/` contains a PDF and separate gene and region AUC
Excel matrices per dataset. The matrices record the displayed TF and
subtype order. Color represents direct gene-based AUC and dot size
represents direct region-based AUC. The shared renderer uses the data
from SCENIC+ `heatmap_dotplot` and arranges the rows and age blocks to
match the manuscript. The subtype strip colors are approximate.

**Figure 3C.** The final pooled notebook plot retains 56 direct +/+
eRegulons after [43 exclusions](figures/3C/exclude.txt). A later saved
spreadsheet output reports 63 rows. Here the PDF and both tables use the
same 56 rows. The plotting script flags differences in the fitted TF set.

| Panel | PCW | TFs in display order |
| --- | --- | --- |
| S4D | 14 | ZNF207, ZBTB16, AFF4 |
| S4D | 16–17 | MITF, ESRRG, ESRRB, MEIS2, LMX1A |
| S4E | 10–11 | SMAD3, RFX3, NFIB |
| S4E | 14 | RB1, NFIB |
| S4E | 16–17 | NFIX, NFIB |

The early S4E notebook also queries FOXG1 and STAT1, with zero matching
direct +/+ rows. The two later S4E lists come from the supplied image.
Confirm those selections against the fitted objects. MC and ISC/IDC
identify the focal populations. All subtypes remain visible for comparison.

## Direct TF-region-gene networks

### Starting material

Supply a fitted SCENIC+ MuData file containing RNA expression, chromatin accessibility, subtype annotations and eRegulon metadata. The script visualizes an existing network. Use the pooled SCENIC+ output from step 3 or an equivalent fitted object.

Use Python with scenicplus, pycisTopic, mudata, pandas, NumPy, NetworkX, Matplotlib, adjustText and openpyxl. The script imports a private SCENIC+ helper, `_get_log2fc_nx`. Check that the installed release exposes it before use.

### Example for the HC panel

From this directory, replace the example input and output paths with the locations in your workspace.

```bash
python GRN/scenicplus_network.py --input work/all/scplus_pipeline/Snakemake/scplusmdata.h5mu --output results/GRN \
  --figure figure3D --subtype HC --tfs ATOH1 BARHL1 IRX2 LHX3 POU4F3
```

This example uses the factors displayed in Figure 3D. The default RMC1 example targets a different cell population. For the MSDC and OSC/HeC networks in Figure S4C, select the matching subtype and TFs from the source object. Use `--figure figureS4C` for the supplementary prefix. The legacy `figure4B` option remains available. The exact supplementary TF lists remain unconfirmed. The script keeps slashes in biological labels and replaces them with underscores in output filenames.

### Reading the results

1. Standard filtering retains direct TF annotations. The script selects the requested factors and restricts targets to the top 2,500 variable genes and 2,500 variable regions.
2. Node colors encode subtype-versus-rest expression or accessibility changes. The edges come from the supplied network and do not establish subtype-specific binding.
3. The output folder receives a PDF and an Excel workbook sharing the stem `<figure>_<subtype>_network`. Inspect the Network, TF, Gene and Region sheets alongside the figure.
