"""Score deafness gene sets and test cell-type enrichment by section."""
import argparse
import pickle
from pathlib import Path

import pandas as pd
import scanpy as sc
import scdrs

from coordinates import export_coordinates

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CT = "means_subtype_rename"
COV = ["total_counts", "n_genes_by_counts"]


def load_section(qs, quick):
    mapping = pd.read_csv(DATA / "qs_to_h5ad_map.csv")
    sample = mapping.loc[mapping.qs == qs, "h5ad"].item()
    filename = DATA / f"{sample}.h5ad"
    adata = scdrs.util.load_h5ad(str(filename), flag_filter_data=False, flag_raw_count=False)
    barcodes = set((DATA / f"{qs}_barcodes.tsv").read_text().split())
    keep = [b for b in adata.obs_names if b in barcodes]
    if len(keep) <= 0.5 * len(barcodes) or not adata.obs_names.is_unique:
        raise ValueError(f"{qs}: check barcode overlap and uniqueness in {filename}")
    adata = adata[keep].copy()
    adata.obs[CT] = adata.obs[CT].astype(object).fillna("Unknown")
    adata.obs[CT] = adata.obs[CT].astype(str)
    if quick:
        index = []
        for _, group in adata.obs.groupby(CT):
            index.extend(group.sample(min(300, len(group)), random_state=0).index)
        adata = adata[index].copy()
    return adata


def gene_sets(adata):
    raw = scdrs.util.load_gs(str(DATA / "all_HL_genes_scDRS_filter.txt"))
    genes = list(dict.fromkeys(g for members, _ in raw.values() for g in members))
    sets = {"all_HL_genes_combined": (genes, [1.0] * len(genes)), **raw}
    features = set(adata.var_names)
    for trait, (members, weights) in sets.items():
        matched = len(features.intersection(members))
        if matched < 10:
            print(f"{trait}: {matched} matched genes. Check coverage.")
        if matched:
            yield trait, members, weights


def run(qs, n_ctrl, quick):
    out = ROOT / "result" / (qs + "_quick" if quick else qs)
    out.mkdir(parents=True, exist_ok=True)
    adata = load_section(qs, quick)
    export_coordinates(adata, out, CT)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    # Preserve the two sequential preprocessing calls in the supplied script.
    scdrs.preprocess(adata, cov=adata.obs[COV].copy())
    scdrs.preprocess(adata, adj_prop=CT)

    scores = {}
    for trait, genes, weights in gene_sets(adata):
        print(qs, trait, flush=True)
        df = scdrs.score_cell(
            data=adata, gene_list=genes, gene_weight=weights,
            ctrl_match_key="mean_var", n_ctrl=n_ctrl, weight_opt="vs",
            return_ctrl_raw_score=False, return_ctrl_norm_score=True, verbose=False,
        )
        if not df["norm_score"].isna().all():
            scores[trait] = df
    if not scores:
        raise ValueError(f"{qs}: no usable scores")
    with (out / "scDRS_scores.pkl").open("wb") as stream:
        pickle.dump(scores, stream)
    pd.DataFrame({t: df["norm_score"] for t, df in scores.items()}).to_csv(
        out / "scDRS_norm_score.csv", index_label="barcode"
    )

    stats, rows = {}, []
    for trait, df in scores.items():
        if df["norm_score"].isna().any():
            continue
        stats[trait] = scdrs.method.downstream_group_analysis(
            adata=adata, df_full_score=df, group_cols=[CT]
        )
        table = stats[trait][CT].copy()
        table.insert(0, "trait", trait)
        rows.append(table.rename_axis(CT).reset_index())
    with (out / "scDRS_group_stats.pkl").open("wb") as stream:
        pickle.dump(stats, stream)
    if not rows:
        raise ValueError(f"{qs}: no complete scores for group analysis")
    pd.concat(rows, ignore_index=True).to_csv(out / "scDRS_group_stats.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--qs", required=True, help="Section ID or all")
    parser.add_argument("--n-ctrl", type=int, default=1000)
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    sections = pd.read_csv(ROOT / "analysis/sections.csv").qs if args.qs == "all" else [args.qs]
    for section in sections:
        run(section, 50 if args.quick else args.n_ctrl, args.quick)
