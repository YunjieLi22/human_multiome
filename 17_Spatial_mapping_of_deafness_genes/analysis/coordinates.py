"""Calculate the section embedding and export both coordinate systems."""
import pandas as pd
import scanpy as sc


def export_coordinates(adata, output, cell_type):
    if "X_pca" in adata.obsm:
        sc.pp.neighbors(adata, n_neighbors=15)
    else:
        sc.pp.neighbors(adata, n_neighbors=15, n_pcs=40)
    sc.tl.umap(adata)
    pd.DataFrame({
        "barcode": adata.obs_names.astype(str),
        "umap1": adata.obsm["X_umap"][:, 0],
        "umap2": adata.obsm["X_umap"][:, 1],
        "x": adata.obsm["spatial"][:, 0],
        "y": adata.obsm["spatial"][:, 1],
        cell_type: adata.obs[cell_type].astype(str).values,
    }).to_csv(output / "coords.csv", index=False)
