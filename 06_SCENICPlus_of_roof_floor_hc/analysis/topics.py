"""Normalize paired RNA, fit MALLET topics and export region sets for one dataset."""
import argparse
import json
import os
import pickle
from pathlib import Path


def dump(obj, path):
    with path.open("wb") as stream:
        pickle.dump(obj, stream)


def prepare(folder, cfg, mallet):
    import numpy as np
    import scanpy as sc
    from pycisTopic.cistopic_class import create_cistopic_object
    from pycisTopic.lda_models import run_cgs_models_mallet, evaluate_models
    from pycisTopic.topic_binarization import binarize_topics
    from pycisTopic.topic_qc import topic_annotation
    from pycisTopic.diff_features import (impute_accessibility, normalize_scores,
                                         find_highly_variable_features, find_diff_features)
    from pycisTopic.utils import region_names_to_coordinates

    prefix, group = cfg["prefix"], cfg["group"]
    rna = sc.read_h5ad(folder / f"{prefix}_RNA.h5ad")
    atac = sc.read_h5ad(folder / f"{prefix}_ATAC.h5ad")
    if not rna.obs_names.is_unique or not atac.obs_names.is_unique or set(rna.obs_names) != set(atac.obs_names):
        raise ValueError("Check paired cell IDs.")
    for data in (rna, atac):
        if data.obs[group].isna().any():
            raise ValueError(f"Missing labels in {group}")
    rna.raw = rna.copy()
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    rna.write(folder / "rna_log.h5ad")
    del rna

    # Accept both chr-start-end and chr:start-end peak names.
    atac.var_names = atac.var_names.str.replace(r"^([^:]+?)-(\d+)-(\d+)$", r"\1:\2-\3", regex=True)
    obj = create_cistopic_object(fragment_matrix=atac.X.T, cell_names=atac.obs_names.tolist(),
                                 region_names=atac.var_names.tolist())
    obj.cell_names = [x.replace("___cisTopic", "") for x in obj.cell_names]
    obj.cell_data.index = obj.cell_names
    obj.cell_data = obj.cell_data.join(atac.obs)
    if obj.cell_data[group].isna().any():
        raise ValueError("Unmatched ATAC barcodes after suffix removal.")
    del atac

    os.environ.setdefault("MALLET_MEMORY", "200G")
    cache = folder / "mallet"
    cache.mkdir(exist_ok=True)
    models = run_cgs_models_mallet(
        mallet, obj, n_topics=cfg["topics"], n_cpu=16, n_iter=500, random_state=555,
        alpha=50, alpha_by_topic=True, eta=0.1, eta_by_topic=False,
        tmp_path=str(cache) + "/", save_path=str(cache) + "/")
    dump(models, folder / "models.pkl")
    obj.add_LDA_model(evaluate_models(models, select_model=cfg["selected"], return_model=True))
    dump(obj, folder / "cisTopicObject.pkl")
    top = binarize_topics(obj, method="ntop", ntop=3000, plot=False)
    otsu = binarize_topics(obj, method="otsu", plot=False)
    cells = binarize_topics(obj, target="cell", method="li", nbins=100, plot=False)
    annot = topic_annotation(obj, annot_var=group, binarized_cell_topic=cells, general_topic_thr=0.2)
    dump(annot, folder / "topic_annotation.pkl")
    imputed = impute_accessibility(obj, selected_cells=None, selected_regions=None, scale_factor=10**6)
    normalized = normalize_scores(imputed, scale_factor=10**4)
    regions = find_highly_variable_features(normalized, min_disp=0.05, min_mean=0.0125,
        max_mean=3, max_disp=np.inf, n_bins=20, n_top_features=None, plot=False)
    markers = find_diff_features(obj, imputed, variable=group, var_features=regions,
        adjpval_thr=0.05, log2fc_thr=np.log2(1.5), n_cpu=5)
    dump(markers, folder / "markers_dict.pkl")
    for kind, sets in [("Topics_otsu", otsu), ("Topics_top_3k", top), ("DARs_cell_type", markers)]:
        path = folder / "region_sets" / kind
        path.mkdir(parents=True, exist_ok=True)
        for key, frame in sets.items():
            name = str(key).replace("/", "_")
            bed = region_names_to_coordinates(frame.index).sort_values(["Chromosome", "Start", "End"])
            bed.to_csv(path / f"{name}.bed", sep="\t", header=False, index=False)


if __name__ == "__main__":
    datasets = json.loads(Path("config/datasets.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=datasets)
    parser.add_argument("--mallet", required=True)
    args = parser.parse_args()
    prepare(Path("work", args.dataset).resolve(), datasets[args.dataset], args.mallet)
