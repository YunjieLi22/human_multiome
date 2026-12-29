# CellOracle | Combine motif hits with peak assignments to define candidate TF inputs per gene.
# Build atac_base_grn.parquet from processed peak-gene pairs and SCENIC+ PWMs.
from pathlib import Path
import json
import random
import argparse
import numpy as np
import pandas as pd
from genomepy.config import config
from gimmemotifs.motif import read_motifs, DIRECT_NAME, INDIRECT_NAME
from celloracle import motif_analysis as ma
from scenicplus_scanner_compat import install

install()

parser = argparse.ArgumentParser(description="Scan SCENIC+ motifs and build the ATAC prior.")
parser.add_argument("--jobs", type=int, required=True)
args = parser.parse_args()

np.random.seed(123)
random.seed(123)
ref = Path("reference/scenicplus_v10")
output = Path("base_grn_scenicplus")
output.mkdir(exist_ok=True)
config["genomes_dir"] = str(Path("reference/genomes").resolve())
peaks = pd.read_csv("base_grn/processed_peak_file.csv").reset_index(drop=True)
assert list(peaks.columns) == ["peak_id", "gene_short_name"]
motifs = read_motifs(str(ref / "human_motifs.pfm"))
factors = pd.read_csv(ref / "human_motif_factors.tsv", sep="\t")
factor_groups = {mid: frame for mid, frame in factors.groupby("motif_id", sort=False)}
for motif in motifs:
    frame = factor_groups[motif.id]
    motif.factors = {kind: sorted(set(frame.loc[frame.evidence.eq(kind), "TF"]))
                     for kind in [DIRECT_NAME, INDIRECT_NAME]}
assert len(motifs) == len({m.id for m in motifs})

tf_names = sorted(set(factors.TF))
matrix = pd.DataFrame(0, index=pd.Index(peaks.peak_id.unique(), name="peak_id"), columns=tf_names, dtype=np.uint8)
chunks = output / "chunks"
chunks.mkdir(exist_ok=True)
chunk_size = 500
for start in range(0, len(motifs), chunk_size):
    part = motifs[start:start + chunk_size]
    checkpoint = chunks / f"motifs_{start:05d}.onehot.parquet"
    print(f"Motifs {start + 1}–{start + len(part)} / {len(motifs)}", flush=True)
    if checkpoint.exists():
        onehot = pd.read_parquet(checkpoint)
    else:
        tfi = ma.TFinfo(peaks, ref_genome="hg38", genomes_dir=config["genomes_dir"])
        tfi.scan(motifs=part, fpr=0.02, n_cpus=args.jobs, TF_formatting=False)
        tfi.filter_motifs_by_score(threshold=10)
        tfi.scanned_filtered.to_parquet(chunks / f"motifs_{start:05d}.filtered_hits.parquet")
        if len(tfi.scanned_filtered):
            tfi.to_dataframe(verbose=False)
            onehot = tfi.TF_onehot.astype(np.uint8)
        else:
            onehot = pd.DataFrame(index=pd.Index([], name="peak_id"))
        pending = checkpoint.with_suffix(".pending.parquet")
        onehot.to_parquet(pending)
        pending.replace(checkpoint)
        del tfi
    if len(onehot):
        assert set(onehot.index) <= set(matrix.index)
        assert set(onehot.columns) <= set(matrix.columns)
        matrix.loc[onehot.index, onehot.columns] = np.maximum(
            matrix.loc[onehot.index, onehot.columns].to_numpy(), onehot.to_numpy())
    del onehot

values = matrix.reindex(peaks.peak_id).reset_index(drop=True)
base = pd.concat([peaks, values], axis=1)
assert len(base) == len(peaks) and base[tf_names].to_numpy().max() == 1
assert not base[["peak_id", "gene_short_name"]].duplicated().any()
pending = output / "atac_base_grn.pending.parquet"
base.to_parquet(pending, index=False)
saved = pd.read_parquet(pending)
pd.testing.assert_frame_equal(saved, base)
pending.replace(output / "atac_base_grn.parquet")
names_file = Path("qc/figure_tf_coverage/figure_tf_names.txt")
names = names_file.read_text().split() if names_file.exists() else []
coverage = []
for name in names:
    hit = base[name].gt(0) if name in tf_names else pd.Series(False, index=base.index)
    coverage.append({"TF": name, "mapped_public_PWMs": factors.loc[factors.TF.eq(name), "motif_id"].nunique(),
                     "peak_gene_pairs": int(hit.sum()),
                     "target_genes": int(base.loc[hit, "gene_short_name"].nunique())})
pd.DataFrame(coverage).to_csv(output / "figure_TF_coverage.csv", index=False)
summary = {"n_PWMs": len(motifs), "n_mapped_TFs": len(tf_names), "n_TFs_with_hits": int(base[tf_names].gt(0).any().sum()),
           "n_peak_gene_pairs": len(base), "n_peaks": peaks.peak_id.nunique(),
           "reference": "hg38", "motif_fpr": 0.02, "cumulative_score_threshold": 10,
           "annotation": "SCENIC+ v10 paired original PWM direct+orthology annotations",
           "Cicero_coaccess_threshold": 0.1, "links_and_perturbations_run": False}
(output / "summary.json").write_text(json.dumps(summary, indent=2))
(output / "base_grn.complete").write_text(pd.Timestamp.now(tz="Asia/Shanghai").isoformat() + "\n")
print(json.dumps(summary, indent=2), flush=True)
