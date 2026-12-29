# Cochlear pseudotime analysis

## Panel guide

[Figure index](../README.md) · [Main workflow](run_all.sh) · [Selected panels](07_select/run.sh)

| Panels | Analysis | Key input or output |
| --- | --- | --- |
| 4P, S6A | [CCA](01_CCA/scripts/cca.R) and [SCORPIUS](02_SCORPIUS/scripts/trajectory.R) | Locked barcodes, CCA coordinates and oriented cell times |
| 4Q | [Primary curves](05_TF_curves/scripts/curves.R) and [additional curves](05_TF_curves/scripts/additional8.R) | LMX1A in OHC, TBX2 in IHC and ATOH1 in both |
| S6B | [Bin signals](03_RNA_GAS/scripts/bins.R) and [assemble matrices](03_RNA_GAS/scripts/matrices.R) | RNA and gene activity in ten ordered bins |
| S6C | [Score concordance](04_RNA_GAS_Motif/scripts/agree.R) and [prepare selected rows](07_select/prepare.R) | RNA, gene activity and motif profiles in curated order |

The trajectory uses 20 CCA dimensions for IHC and 30 for OHC. Stage medians orient time toward differentiated cells. Curves use local linear smoothing with span 0.3 after moving averages. The concordance rule requires both RNA-motif correlations to reach 0.5, a minimum leave-one-bin-out correlation of 0.35 and RNA detection in at least five bins. The final display list can include additional genes. Gene activity correlations are descriptive.

This code follows the final workflow in the original `fina` directory.
The final per-panel plotting scripts are preserved, including individual edits.
Large inputs and results are kept outside this code directory.

## Workflow

- `01_CCA` normalizes RNA, runs PCA and CCA integration, and calculates UMAP.
- `02_SCORPIUS` infers and orients trajectories and assigns ten pseudotime bins.
- `03_RNA_GAS` prepares fragments and Signac gene activity, selects RNA markers,
  and calculates binned RNA and GAS matrices.
- `04_RNA_GAS_Motif` calculates chromVAR scores, differential motifs and
  RNA/GAS/motif agreement.
- `05_TF_curves` calculates TF curves and smoothing.
- `07_select` prepares the selected final panels.
- `00_config` holds plot settings and CCA/UMAP parameters.

## Prepare a workspace

Use `python prepare_workspace.py --source ORIGINAL_FINA --workspace NEW_WORKSPACE`.
This copies the code and cached inputs, including locked cell orders, to an empty
workspace. It also copies plot data for standalone rendering. Keep the source
unchanged. The original large RDS, fragments and reference files are not copied.

Activate the R/Seurat/Signac/SCORPIUS/chromVAR environment and the Python
environment needed for fragment preparation. Set `COCHLEA_RDS` to the original
RNA/ATAC Seurat RDS. For ATAC score rebuilding also set `COCHLEA_FRAGMENTS` to the
fragment directory and `COCHLEA_FASTA_FAI` to the matching hg38 FASTA index.

## Run

From the new workspace, `bash run_all.sh` recalculates the main workflow using
cached GAS and chromVAR scores. Set `REBUILD_ATAC_SCORES=1` to rebuild those scores
from fragments. Locked cell orders, selected versions and agreement tables
are used to preserve the final figure definitions. Recalculation can stop if
results differ from the locked selections.

The main run also calculates the eight additional TF curves, renders both
lineages, runs `07_select/run.sh` and checks the outputs. The selected panels
are packaged using zip and unzip. The workflow stops on a failed step.

- Figure 4P uses `02_SCORPIUS/<lineage>/trajectory/UMAP_trajectory.pdf`.
- Figure 4Q uses the ATOH1 curves in `07_select/<lineage>/TF_curves/individual_TFs/`
  and the OHC LMX1A and IHC TBX2 curves in `06_Final_figures/<lineage>/individual_TFs/`.
- Figure S6C uses the genes in `07_select/genes.txt` and is written to
  `07_select/<lineage>/RNA_GAS_Motif/RNA_GAS_Motif.pdf`.

To render again, use `bash replot_all.sh` for the main plots and
`bash 07_select/run.sh` for the selected panels. Run `bash check.sh` for the
main quality checks and the figure index in `qc/figure_index.txt`.

The scripts have been organized without running the analysis. The original
workflow used R 4.2 and included additional input-dependent checks. The cached
inputs and original reference files are required for reproduction.
