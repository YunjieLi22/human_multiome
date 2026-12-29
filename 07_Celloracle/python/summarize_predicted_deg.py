# CellOracle | Collect subtype response tables and separate positive and negative model predictions.
# Summarize predicted responses using FDR and absolute log2-change thresholds.
import argparse
from pathlib import Path
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--input", required=True)
parser.add_argument("--output", required=True)
args = parser.parse_args()
out = Path(args.output)
out.mkdir(parents=True, exist_ok=True)
files = sorted(Path(args.input).glob("*_response_by_subtype.csv"))
if not files:
    raise ValueError("No response files found")
data = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
data.to_csv(out / "batchdeg.csv", index=False)
sig = data.loc[(data.FDR < 0.05) & (data.mean_predicted_log2_change.abs() > 0.3)]
rows = []
for (tf, subtype), _ in data.groupby(["perturbed_TF", "subtype_merge"]):
    sub = sig.loc[(sig.perturbed_TF == tf) & (sig.subtype_merge == subtype)]
    # Split retained genes by the sign of the estimated response to TF loss.
    up = sub.loc[sub.mean_predicted_log2_change > 0, "gene"].tolist()
    down = sub.loc[sub.mean_predicted_log2_change < 0, "gene"].tolist()
    rows.append([tf, subtype, 0.05, 0.3, len(up), len(down), ";".join(up), ";".join(down)])
pd.DataFrame(rows, columns=["perturbed_TF", "subtype_merge", "FDR_cutoff",
    "abs_log2_change_cutoff", "n_up", "n_down", "upregulated_genes",
    "downregulated_genes"]).to_csv(out / "gene_lists_FDR005_log2change03.csv", index=False)
