"""Export regulon specificity scores separately from the panel AUC matrices."""
import argparse
import json
from pathlib import Path
import mudata
from scenicplus.RSS import regulon_specificity_scores

datasets = json.loads(Path("config/datasets.json").read_text())
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("dataset", choices=datasets)
dataset = parser.parse_args().dataset
folder = Path("work", dataset)
obj = mudata.read(str(folder / "scplus_pipeline/Snakemake/scplusmdata.h5mu"))
rss = regulon_specificity_scores(
    scplus_mudata=obj, variable="scRNA_counts:" + datasets[dataset]["group"],
    modalities=["direct_gene_based_AUC", "extended_gene_based_AUC"])
rss.to_csv(folder / "regulon_specificity.csv")
