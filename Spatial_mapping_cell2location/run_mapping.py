"""Estimate reference signatures and map cell types to Stereo-seq locations."""

import argparse
import json
import logging
import platform
from importlib.metadata import version
from pathlib import Path

RBC_GENES = [
    "HBA1", "HBA2", "HBB", "HBG1", "HBG2", "HBD", "HBM", "HBQ1", "HBZ",
    "ALAS2", "SLC4A1",
]
FILTER = dict(cell_count_cutoff=5, cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)
PRIORS = dict(N_cells_per_location=1.3, detection_alpha=20)
EPOCHS = 3000
DRAWS = 1000


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=Path("sn_reference.h5ad"))
    parser.add_argument("--spatial", type=Path, default=Path("stereodata.h5ad"))
    parser.add_argument("--batch", required=True, action="append",
                        help="Exact reference batch label. Repeat for multiple batches.")
    parser.add_argument("--out", type=Path, required=True, help="New output directory.")
    parser.add_argument("--seed", type=int, default=0, help="scvi-tools seed (default 0).")
    parser.add_argument("--check-only", action="store_true",
                        help="Validate inputs and filter genes without training.")
    args = parser.parse_args()
    for path in (args.reference, args.spatial):
        if not path.is_file():
            parser.error(f"Missing input file: {path}")
    if args.out.exists():
        parser.error(f"Choose a new output directory: {args.out}")
    return args


def validate(data, name):
    """Check raw counts in bounded blocks, including sparse matrices."""
    import numpy as np
    from scipy.sparse import issparse

    if not data.n_obs or not data.n_vars or data.X is None:
        raise ValueError(f"{name}: empty data or missing X.")
    if not data.var_names.is_unique or data.var_names.str.strip().isin([""]).any():
        raise ValueError(f"{name}: gene symbols must be unique and nonempty.")
    for start in range(0, data.n_obs, 256):
        block = data.X[start:start + 256]
        values = block.data if issparse(block) else block
        if (not np.isfinite(values).all() or (values < 0).any()
                or not np.equal(values, np.floor(values)).all()):
            raise ValueError(f"{name}: expected finite nonnegative integer counts in X.")


def save_plot(path):
    import matplotlib.pyplot as plt

    plt.savefig(path, bbox_inches="tight", dpi=300)
    plt.close()


def prepare_reference(path, batches, folder):
    import scanpy as sc
    from cell2location.utils.filtering import filter_genes

    ref = sc.read_h5ad(path)
    if "batch" not in ref.obs or "x" not in ref.var:
        raise ValueError("Reference requires obs['batch'] and var['x'].")
    labels = ref.obs["batch"].astype("string")
    missing = set(batches).difference(labels.dropna())
    if missing:
        raise ValueError(f"Unknown reference batches: {sorted(missing)}")
    ref = ref[labels.isin(batches).to_numpy(dtype=bool)].copy()
    ref.raw = None
    for key in ("sample", "celltype"):
        if key not in ref.obs or ref.obs[key].isna().any():
            raise ValueError(f"Missing reference annotations in obs[{key!r}].")
    if ref.var["x"].isna().any():
        raise ValueError("Missing gene symbols in reference var['x'].")
    ref.var_names = ref.var["x"].astype(str).to_numpy()
    ref.var["SYMBOL"] = ref.var_names
    ref = ref[:, ~ref.var_names.isin(RBC_GENES)].copy()
    validate(ref, "Reference")
    logging.info("Reference cells by type:\n%s", ref.obs["celltype"].value_counts())
    selected = filter_genes(ref, **FILTER)
    save_plot(folder / "reference_filter_genes.pdf")
    return ref[:, selected].copy()


def prepare_spatial(path, genes):
    import numpy as np
    import scanpy as sc
    from scipy.sparse import issparse

    spatial = sc.read_h5ad(path)
    spatial = spatial[:, ~spatial.var_names.isin(RBC_GENES)].copy()
    validate(spatial, "Spatial")
    spatial.var["SYMBOL"] = spatial.var_names
    mt = spatial.var_names.str.startswith("MT-")
    spatial.var["MT_gene"] = mt
    counts = spatial[:, mt].X
    spatial.obsm["MT"] = counts.toarray() if issparse(counts) else np.asarray(counts)
    spatial.uns["mt_gene_names"] = spatial.var_names[mt].tolist()
    shared = np.intersect1d(spatial.var_names[~mt], genes)
    if not shared.size:
        raise ValueError("No shared genes after filtering. Check gene identifiers.")
    return spatial[:, shared].copy()


def estimate_signatures(ref, folder):
    from cell2location.models import RegressionModel

    RegressionModel.setup_anndata(adata=ref, batch_key="sample", labels_key="celltype")
    model = RegressionModel(ref)
    model.train(max_epochs=EPOCHS)
    model.plot_history(20)
    save_plot(folder / "reference_train_plot.pdf")
    ref = model.export_posterior(
        ref, sample_kwargs={"num_samples": DRAWS, "batch_size": 2500}
    )
    model.save(str(folder), overwrite=True)
    ref.write_h5ad(folder / "sc_ref_all_celltype.h5ad")
    model.plot_QC()
    save_plot(folder / "reference_plot_QC.pdf")

    key = "means_per_cluster_mu_fg"
    names = ref.uns["mod"]["factor_names"]
    table = ref.varm[key] if key in ref.varm else ref.var
    signatures = table[[f"{key}_{name}" for name in names]].copy()
    signatures.columns = names
    return signatures


def map_locations(spatial, signatures, folder):
    from cell2location.models import Cell2location

    Cell2location.setup_anndata(adata=spatial)
    model = Cell2location(
        spatial, cell_state_df=signatures.loc[spatial.var_names].copy(), **PRIORS
    )
    model.train(max_epochs=EPOCHS, batch_size=None, train_size=1)
    model.plot_history(1000)
    save_plot(folder / "spatial_train_plot.pdf")
    spatial = model.export_posterior(
        spatial, sample_kwargs={"num_samples": DRAWS, "batch_size": spatial.n_obs}
    )
    model.save(str(folder / "_0"), overwrite=False)
    spatial.write_h5ad(folder / "sp_vis_0.h5ad")
    # Preserve both original filenames for downstream analyses of the single split.
    spatial.write_h5ad(folder / "sp_adata_join.h5ad")


def main():
    args = parse_args()
    import matplotlib as mpl

    mpl.use("Agg")
    mpl.rcParams["pdf.fonttype"] = 42
    import scvi

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    scvi.settings.seed = args.seed
    args.out.mkdir(parents=True, exist_ok=False)
    ref_dir = args.out / "reference"
    ref_dir.mkdir()
    packages = ["cell2location", "scvi-tools", "torch", "pyro-ppl", "scanpy",
                "anndata", "numpy", "pandas", "scipy", "matplotlib"]
    metadata = {
        "reference": args.reference.name, "spatial": args.spatial.name,
        "batches": args.batch, "seed": args.seed, "check_only": args.check_only,
        "filter": FILTER, "excluded_genes": RBC_GENES, "priors": PRIORS,
        "epochs_per_model": EPOCHS, "posterior_samples": DRAWS,
        "python": platform.python_version(),
        "versions": {pkg: version(pkg) for pkg in packages},
    }
    ref = prepare_reference(args.reference, args.batch, ref_dir)
    spatial = prepare_spatial(args.spatial, ref.var_names)
    metadata.update(reference_shape=ref.shape, spatial_shape=spatial.shape)
    (args.out / "run.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    logging.info("Filtered reference %s, aligned spatial data %s", ref.shape, spatial.shape)
    if args.check_only:
        return

    signatures = estimate_signatures(ref, ref_dir)
    del ref
    folder = args.out / "cell2location" / "cell2location_map"
    folder.mkdir(parents=True)
    map_locations(spatial, signatures, folder)
    logging.info("Mapping complete. Results saved to %s", args.out)


if __name__ == "__main__":
    main()
