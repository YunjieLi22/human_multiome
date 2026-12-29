# CellOracle | Display counts of thresholded model predictions across TFs and subtypes.
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import argparse
parser = argparse.ArgumentParser()
parser.add_argument("--input", required=True, help="Directory of subtype response CSVs")
parser.add_argument("--output", required=True)
args = parser.parse_args()
source = Path(args.input)
out = Path(args.output)
out.mkdir(parents=True, exist_ok=True)
thresholds = [0, 0.1, 0.3, 0.5]
effect = "mean_predicted_log2_change"
rows = []
reference = None
for path in sorted(source.glob("*_response_by_subtype.csv")):
    tf = path.name.split("_response_by_subtype.csv")[0]
    d = pd.read_csv(path)
    keys = ["subtype_merge", "gene"]
    if not d.perturbed_TF.eq(tf).all() or d[keys].isna().any().any() or d.duplicated(keys).any():
        raise ValueError(f"Invalid TF or gene identifiers in {path}")
    if not np.isfinite(d[effect]).all() or not d.FDR.dropna().between(0, 1).all():
        raise ValueError(f"Invalid effect or FDR in {path}")
    sizes = d.groupby("subtype_merge").size()
    if reference is None:
        reference = sizes
    if not sizes.equals(reference):
        raise ValueError(f"Inconsistent subtype coverage in {path}")
    significant = d.loc[d.FDR.lt(0.05)]
    for subtype in sizes.index:
        x = significant.loc[significant.subtype_merge.eq(subtype), effect]
        for t in thresholds:
            up, down = int((x > t).sum()), int((x < -t).sum())
            total = int((x.abs() > t).sum())
            assert total == up + down
            q = significant.loc[x.index, "FDR"]
            medians = [q[mask].median() for mask in (x.abs() > t, x > t, x < -t)]
            rows.append((tf, subtype, t, total, up, down, *medians))

directions = ["total", "up", "down"]
median_cols = [f"median_FDR_{d}" for d in directions]
counts = pd.DataFrame(rows, columns=["TF", "subtype", "threshold", *directions, *median_cols])
assert np.array_equal(counts[median_cols].isna().values, counts[directions].eq(0).values)
counts.to_csv(out / "bubble_counts_fdr.csv", index=False)
assert (counts.groupby(["TF", "subtype"])[["total", "up", "down"]].diff().fillna(0) <= 0).all().all()
tfs = sorted(counts.TF.unique())
types = list(reference.index)
# Fixed count intervals keep single-gene responses visible in all panels.
ends = np.array([1, 5, 15, 50, 150, 500, 1500, 5000])
labels = ["1", "2–5", "6–15", "16–50", "51–150", "151–500", "501–1500", "1501–5000"]
areas = np.array([5, 12, 24, 42, 70, 100, 135, 170])
last = int(np.searchsorted(ends, counts.total.max()))
assert last < len(ends)
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})
fdr_values = counts[median_cols].to_numpy()
floor = np.nanmin(fdr_values[fdr_values > 0])
norm = matplotlib.colors.Normalize(-np.log10(.05), np.ceil(-np.log10(floor)))
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("fdr", ["#9bc8de", "#397eaa", "#103455"])
for t in thresholds:
    frame = counts.loc[counts.threshold.eq(t)].set_index(["TF", "subtype"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 14), sharey=True)
    fig.subplots_adjust(left=.074, right=.988, bottom=.125, top=.994, wspace=.09)
    for ax, direction, label in zip(axes, directions, ["All responses", "Upregulated", "Downregulated"]):
        m = frame[direction].unstack().loc[tfs, types].to_numpy()
        q = frame[f"median_FDR_{direction}"].unstack().loc[tfs, types].to_numpy()
        y, x = np.nonzero(m)
        for row in range(0, len(tfs), 2):
            ax.axhspan(row-.5, row+.5, color="#f2f4f5", lw=0, zorder=0)
        ax.scatter(x, y, s=areas[np.searchsorted(ends, m[y, x])],
                   c=-np.log10(np.maximum(q[y, x], floor)), cmap=cmap, norm=norm, linewidths=0)
        ax.set(xlim=(-.5, len(types)-.5), ylim=(len(tfs)-.5, -.5), xlabel=label)
        ax.set_xticks(range(len(types)))
        ax.set_xticklabels(types, rotation=60, ha="right", fontsize=8)
        ax.set_yticks(range(len(tfs)))
        ax.set_yticklabels(tfs, fontsize=8)
        ax.tick_params(length=0, pad=3)
        for spine in ax.spines.values():
            spine.set_visible(False)
    handles = [axes[0].scatter([], [], s=areas[i], color="#56646d", linewidths=0) for i in range(last+1)]
    fig.legend(handles, labels[:last+1], title="Number of genes", loc="center",
               ncol=last+1, frameon=False, fontsize=9, bbox_to_anchor=(.32, .032))
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap),
                      cax=fig.add_axes([.64, .038, .28, .009]), orientation="horizontal")
    cb.set_label("−log10(median FDR)")
    for ext in ["pdf", "png"]:
        fig.savefig(out / f"bubble_threshold_{t:g}.{ext}", dpi=180)
    plt.close(fig)
print(len(tfs), len(types), counts.groupby("threshold").total.sum().to_dict())
