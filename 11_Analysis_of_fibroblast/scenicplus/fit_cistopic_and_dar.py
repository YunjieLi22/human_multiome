# Mesenchymal analysis | Model accessible regions as topics and export subtype-specific regions for motif analysis.
from pathlib import Path
import pickle
import os
import argparse
import anndata as ad
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from pycisTopic.cistopic_class import create_cistopic_object
from pycisTopic.lda_models import run_cgs_models_mallet, evaluate_models
from pycisTopic.topic_binarization import binarize_topics
from pycisTopic.utils import region_names_to_coordinates
parser = argparse.ArgumentParser(description="Fit cisTopic and export subtype DAR region sets.")
parser.add_argument("--work", required=True)
parser.add_argument("--mallet", required=True)
parser.add_argument("--jobs", type=int, required=True)
parser.add_argument("--memory", required=True)
args = parser.parse_args()
work = Path(args.work).resolve()
for folder in ("tmp", "models","h5ad"):
    (work / folder).mkdir(exist_ok=True)

obs = pd.read_csv(work / "cells.tsv", sep="\t", index_col="cell_id")
genes = (work / "genes.tsv").read_text().splitlines()
bed = pd.read_csv(work / "peaks.bed", sep="\t", header=None)
regions = (bed[0] + ":" + bed[1].astype(str) + "-" + bed[2].astype(str)).tolist()

rna = mmread(str(work / "rna.mtx")).T.tocsr().astype("float32")
atac = mmread(str(work / "atac.mtx")).tocsr()
assert rna.shape == (len(obs), len(genes))
assert atac.shape == (len(regions), len(obs))

adata = ad.AnnData(X=rna, obs=obs.copy(), var=pd.DataFrame(index=genes))
adata.raw = adata.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.write_h5ad(str(work / "h5ad") + "/" + "rna.h5ad")
topic = create_cistopic_object(
    atac, cell_names=obs.index.tolist(), region_names=regions,
    project=work.name, min_cell=1, tag_cells=False
)
assert list(topic.cell_names) == adata.obs_names.tolist()
topic.add_cell_data(obs)
os.environ['MALLET_MEMORY'] = args.memory
models = run_cgs_models_mallet(
    topic, n_topics=[20, 30, 40], n_cpu=args.jobs, n_iter=500,
    random_state=555, alpha=50, alpha_by_topic=True,
    eta=0.1, eta_by_topic=False,
    tmp_path=str(work / "tmp") + "/",
    save_path=str(work / "models") + "/",
    mallet_path=args.mallet
)
model = evaluate_models(models, plot=False, save=str(work / "topic_models.pdf"))
topic.add_LDA_model(model)
print(f"Selected a model with {model.n_topic} topics")

with (work / "cistopic.pkl").open("wb") as f:
    pickle.dump(topic, f)
from tempfile import TemporaryDirectory

import numpy as np
from pycisTopic.topic_qc import compute_topic_metrics, topic_annotation
from pycisTopic.diff_features import (
    impute_accessibility,
    normalize_scores,
    find_highly_variable_features,
    find_diff_features,
)

# Select representative peaks per topic
region_sets = {
    "Topics_otsu": binarize_topics(
        topic, target="region", method="otsu", plot=False
    ),
    "Topics_top_3k": binarize_topics(
        topic, target="region", method="ntop", ntop=3000, plot=False
    ),
}

# Annotate topics by subtype and save QC metrics
binarized_cell_topic = binarize_topics(
    topic, target="cell", method="li", nbins=100, plot=False
)

compute_topic_metrics(topic).to_csv(work / "topic_metrics.csv")

topic_annot = topic_annotation(
    topic,
    annot_var="subtype",
    binarized_cell_topic=binarized_cell_topic,
    general_topic_thr=0.2,
)
topic_annot.to_csv(work / "topic_annotation_subtype.csv")

# Impute accessibility and select variable regions after normalization
imputed_acc = impute_accessibility(topic, scale_factor=10**6)
normalized_acc = normalize_scores(imputed_acc, scale_factor=10**4)

variable_regions = find_highly_variable_features(
    normalized_acc,
    min_disp=0.05,
    min_mean=0.0125,
    max_mean=3,
    max_disp=np.inf,
    n_bins=20,
    n_top_features=None,
    plot=False,
)
del normalized_acc

print(f"Variable regions for DAR testing - {len(variable_regions)}", flush=True)
if len(variable_regions) == 0:
    raise ValueError("No variable regions available for DAR testing")

# Compare each subtype against all other cells using a short Ray path
with TemporaryDirectory(prefix="ray-", dir="/tmp") as ray_tmp:
    dars = find_diff_features(
        topic,
        imputed_acc,
        variable="subtype",
        var_features=variable_regions,
        contrasts=None,
        adjpval_thr=0.05,
        log2fc_thr=np.log2(1.5),
        n_cpu=args.jobs,
        _temp_dir=ray_tmp,
    )
del imputed_acc

# Save DAR statistics
dar_tables = work / "DARs_tables"
dar_tables.mkdir(exist_ok=True)

for subtype, table in dars.items():
    table.to_csv(dar_tables / f"{subtype}.csv")
    print(f"{subtype} has {len(table)} DARs", flush=True)

# Export Otsu, top 3000 and subtype DAR regions as BED
region_sets["DARs_subtype"] = dars
bed_columns = ["Chromosome", "Start", "End"]

for folder, sets in region_sets.items():
    dest = work / "region_sets" / folder
    dest.mkdir(parents=True, exist_ok=True)

    for name, peaks in sets.items():
        if peaks.empty:
            continue

        coords = region_names_to_coordinates(peaks.index.tolist())
        coords[bed_columns].sort_values(bed_columns).to_csv(
            dest / f"{name}.bed", sep="\t", header=False, index=False
        )

print(f"Exported SCENIC+ region sets to {work / 'region_sets'}", flush=True)



    
    




