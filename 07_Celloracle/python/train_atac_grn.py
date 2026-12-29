# CellOracle | Fit the shared model for flow plots and predicted expression changes.
# Train the CellOracle GRN using the ATAC-derived base GRN.
# Adapted from all_age_atac.ipynb. Input H5AD must contain raw counts and UMAP metadata.
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

parser = argparse.ArgumentParser()
for name in ["h5ad", "metadata", "base-grn", "output"]:
    parser.add_argument("--" + name, required=True)
parser.add_argument("--jobs", type=int, required=True)
args = parser.parse_args()
output = Path(args.output)
output.mkdir(parents=True, exist_ok=True)

adata = sc.read_h5ad(args.h5ad)
metadata = pd.read_csv(args.metadata, index_col=0)
metadata = metadata.loc[adata.obs_names].copy()
adata.obs = metadata
adata.obsm["X_umap"] = adata.obs[["UMAP1", "UMAP2"]].to_numpy()


adata.layers["counts"] = adata.raw[:, adata.var_names].X.copy()
adata.layers["data"] = adata.X.copy()
adata.X = adata.layers["counts"].copy()
sc.pp.filter_genes(adata, min_cells=3)

sc.pp.normalize_per_cell(adata, key_n_counts='nCount_RNA')
filter_result = sc.pp.filter_genes_dispersion(adata.X,
                                              flavor='cell_ranger',
                                              n_top_genes=3000,
                                              log=False)
all_genes = list(set(adata.var_names[filter_result.gene_subset]) | set([
    "MEIS2", "OTX1", "OTX2", "SIX2", "FOXP2", "LEF1", "NR3C1", "PRDM6",
    "TBL1XR1", "E2F3", "E2F7", "E2F8", "FOXM1", "EGR1", "JUN", "UBE2K",
    "ZNF529", "MEIS1", "PAX2", "RAB18", "SF1", "CHD1", "CHD2", "KLF12",
    "MEF2A", "MTF2", "TCF12", "MYNN", "NFIB", "NFIX", "EBF1", "ISL1",
    "MXI1", "SOX5", "SOX6", "THRB", "EBF3", "SOX13", "SOX2", "TCF7L1",
    "TCF7L2", "ZNF69", "ATOH1", "BARHL1", "IRX2", "LHX3", "PBX1",
    "POU4F3", "RFX3", "ZFHX2", "ZNF441", "ZSCAN30", "EMX2", "ETV5",
    "GATA2", "GATA3", "IKZF2", "LIN28B", "NCOA1", "NF1", "NFE2L2",
    "REST", "SOX4"
]))
adata = adata[:, all_genes]
sc.pp.normalize_per_cell(adata)
adata.raw = adata.copy()
adata.layers["raw_count"] = adata.raw.X.copy()

base_grn = pd.read_parquet(args.base_grn)
oracle = co.Oracle()
adata.X = adata.layers["raw_count"].copy()
oracle.import_anndata_as_raw_count(
    adata=adata, cluster_column_name="subtype_merge", embedding_name="X_umap"
)
oracle.import_TF_data(TF_info_matrix=base_grn)
oracle.perform_PCA()
n_comps = np.where(np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_)) > 0.002))[0][0]
n_comps = min(n_comps, 50)
k = int(0.025 * oracle.adata.shape[0])
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True,
                      b_sight=k*8, b_maxl=k*4, n_jobs=args.jobs)
links = oracle.get_links(cluster_name_for_GRN_unit="subtype_merge", alpha=10, verbose_level=10)
# Retain up to 2,000 links per network ranked by absolute coefficient after filtering.
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
links.get_network_score()
links.to_hdf5(file_path=str(output / "atac_links.celloracle.links"))
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)
oracle.to_hdf5(str(output / "atac_all_age_process.celloracle.oracle"))
