"""Fit independent MultiVI models and export barcode-indexed coordinates."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
from anndata import AnnData
from prepare import prepare


def fit(folder, phase, epochs=None):
    scvi.settings.seed = 0
    data = prepare(folder)
    batch = "stage" if phase == "all" else "sample"
    cov = "sample" if phase == "all" else "age"
    # Within a single age the age covariate is constant.
    covariates = [cov] if data.obs[cov].nunique() > 1 else None
    if data.obs[batch].nunique() < 2:
        print(f"{folder}: only one {batch} level. No between-batch contrast.")
    scvi.model.MULTIVI.setup_mudata(
        data, batch_key=batch, categorical_covariate_keys=covariates,
        modalities={"rna_layer": "rna", "atac_layer": "atac",
                    "batch_key": "rna", "categorical_covariate_keys": "rna"},
    )
    model = scvi.model.MULTIVI(data, n_genes=data.mod["rna"].n_vars,
                              n_regions=data.mod["atac"].n_vars)
    options = {} if epochs is None else {"max_epochs": epochs}
    model.train(**options)
    model.save(str(folder / "model"), overwrite=True)
    latent = model.get_latent_representation()
    if not np.isfinite(latent).all():
        raise ValueError(f"Nonfinite latent values in {folder}")
    pd.DataFrame(latent, index=data.obs_names).to_csv(folder / "latent.csv", index_label="barcode")
    if phase == "all":
        embedding = AnnData(X=latent)
        embedding.obsm["X_multivi"] = latent
        sc.pp.neighbors(embedding, use_rep="X_multivi")
        sc.tl.umap(embedding, min_dist=0.2)
        pd.DataFrame(embedding.obsm["X_umap"], index=data.obs_names).to_csv(
            folder / "umap.csv", index_label="barcode"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["lineage", "stage", "all"])
    args = parser.parse_args()
    root = Path("results/multiVI")
    for run in (root / f"{args.phase}.txt").read_text().splitlines():
        fit(root / run, args.phase)
