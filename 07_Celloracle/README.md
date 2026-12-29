# CellOracle workflows

## Figures 3E-F and S4F

[Figure index](../README.md) · [Input export](R/prepare_celloracle_input.R) · [Model training](python/train_atac_grn.py)

Start with the annotated Seurat object, paired ATAC information, matching genome FASTA and index, and cell metadata. Prepare the ATAC prior as described below, then train once. Both branches load the same fitted Oracle object.

| Panel | Entry point after training | Interpretation |
| --- | --- | --- |
| 3E | [Simulate responses](python/batch_predicted_deg.py), then [summarize](python/summarize_predicted_deg.py) | Predicted response counts. The included bubble plots differ from the final horizontal layout. |
| 3F, S4F | [Project shifts](python/plot_perturbation_flows.py) | Simulated TF loss projected onto UMAP |

Training uses balanced neighbor imputation, subtype networks with alpha 10 and a link filter of 0.001 with up to 2,000 links. Simulation propagates changes for three steps. For the response tables, supply an independent biological sample ID to `--sample-col`. Confirm how batches map to donors before interpreting sample counts. The one-sample test uses group means of predicted changes and BH correction across eligible genes within each TF and subtype.

Use R with Seurat, Signac and Cicero for preparation and Python with CellOracle, Scanpy, NumPy, pandas, SciPy and statsmodels for modeling. Keep barcode identities and genome coordinates consistent across the two environments.

## R
- `R/prepare_celloracle_input.R` subsamples by subtype and age and exports Seurat input. Supply the original project directory as the argument. It writes into that project.

## Python
- `train_atac_grn.py` trains the ATAC-based GRN and saves the Oracle and links. Supply `--h5ad`, `--metadata`, `--base-grn`, `--output`, and `--jobs`. Use the ATAC prior produced by build_atac_base_grn.py.
- `plot_perturbation_flows.py` loads a trained Oracle and plots simulated KO flows. Supply `--oracle` and `--output`.
- `batch_predicted_deg.py` simulates each valid TF and summarizes predicted changes by donor and subtype. Supply `--oracle`, `--output`, and `--sample-col`. The sample column must identify independent biological donors.
- `summarize_predicted_deg.py` combines response CSVs and writes gene lists using FDR < 0.05 and absolute predicted log2 change > 0.3. Supply `--input` and `--output`.
- `plot_deg_bubbles.py` creates thresholded DEG bubble plots. Supply `--input` and `--output`.

## Provenance
Training follows all_age_atac.ipynb. Flow plotting follows all_age.py.
Donor-level analysis follows the batch cell in deg_batch.ipynb. The summary
script reconstructs the indicated thresholds from the existing summary filenames.
The original files and results remain unchanged. These scripts have not been run.


## ATAC base GRN generation

Run these steps from a separate working directory containing the analysis inputs.
The scripts use paths relative to that working directory. The script paths below
refer to the organized code directory.

1. `R/build_cicero_connections.R SEURAT_RDS ORACLE_METADATA_CSV GENOME_FASTA_FAI`
   creates Cicero connections using ATAC LSI and the Oracle cell set.
2. `python python/prepare_peak_gene_pairs.py --fasta GENOME_FASTA`
   creates `base_grn/processed_peak_file.csv`. Supply the matching hg38 FASTA
   and its .fai index. The working directory must contain the Cicero outputs.
3. `python python/prepare_scenicplus_motifs.py` downloads the public SCENIC+
   resources and maps individual PWMs to direct and orthology TF annotations.
4. `python python/build_atac_base_grn.py --jobs N` scans the peaks in batches
   and writes `base_grn_scenicplus/atac_base_grn.parquet`. Select N for the
   allocated resources. The working directory must retain `reference/genomes`
   and the outputs of steps 2 and 3.
5. Pass that parquet file to `python/train_atac_grn.py --base-grn` along with
   the H5AD, metadata, output directory and job count. Use the resulting
   `atac_all_age_process.celloracle.oracle` for both flow and DEG scripts.

The public PWM workflow follows the original SCENIC+ alternative prior.
It retains direct and orthology annotations. These annotations do not establish
intrinsic DNA-binding specificity for cofactors. The original promoter prior
is a separate workflow. No scans or model training have been run here.
