# CellOracle | Link accessible peaks to genes through promoter proximity and coaccessibility.
# Integrate Cicero coaccessibility with promoter TSS annotations.
from pathlib import Path
import shutil
import argparse
import random
import numpy as np
import pandas as pd
from genomepy.config import config
from celloracle import motif_analysis as ma

np.random.seed(123)
random.seed(123)
parser = argparse.ArgumentParser(description="Prepare peak-gene pairs for the ATAC prior.")
parser.add_argument("--fasta", required=True, help="hg38 FASTA with a matching .fai")
args = parser.parse_args()
genomes = Path("reference/genomes").resolve()
genome = genomes / "hg38"
genome.mkdir(parents=True, exist_ok=True)
reference = Path(args.fasta).resolve()
fasta = genome / "hg38.fa"
if not fasta.exists():
    fasta.symlink_to(reference)
if not Path(str(fasta) + ".fai").exists():
    shutil.copyfile(str(reference) + ".fai", str(fasta) + ".fai")
config["genomes_dir"] = str(genomes)
Path("base_grn").mkdir(exist_ok=True)
peaks = pd.read_csv("cicero/all_peaks.csv", index_col=0)["x"].values
connections = pd.read_csv("cicero/cicero_connections.csv", index_col=0)
connections = connections.dropna(subset=["coaccess"])
# Explicitly include both directions before promoter-to-distal integration.
reverse = connections.rename(columns={"Peak1": "Peak2", "Peak2": "Peak1"})
connections = pd.concat([connections, reverse]).drop_duplicates(["Peak1", "Peak2"])
tss = ma.get_tss_info(peak_str_list=peaks, ref_genome="hg38")
tss.to_csv("base_grn/tss_peaks.csv", index=False)
annotated = ma.integrate_tss_peak_with_cicero(tss, connections)
annotated.to_csv("base_grn/peak_gene_all_scores.csv", index=False)
selected = annotated.loc[annotated.coaccess >= 0.1, ["peak_id", "gene_short_name"]].drop_duplicates().reset_index(drop=True)
selected = ma.check_peak_format(selected, ref_genome="hg38", genomes_dir=str(genomes))
assert len(selected) > 0, "No annotated peaks passed filtering"
selected.to_csv("base_grn/processed_peak_file.csv", index=False)
