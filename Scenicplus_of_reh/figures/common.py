"""Use the SCENIC+ dot plot data for both the panel and its source tables."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE.parent / "config/datasets.json").read_text())
GENE, REGION = "direct_gene_based_AUC", "direct_region_based_AUC"
KEY = "direct_e_regulon_metadata"
# Approximate annotation colors from the supplied panels.
COLORS = dict(zip(DATA["all"]["order"], [
    "#ff9f9e", "#cea59f", "#85db90", "#ee54da", "#00bfd0", "#b8d5f6",
    "#f98724", "#138bca", "#f8322e", "#bc50ea", "#ffa5d8", "#dfc4e7",
    "#ffb14d", "#ffc589", "#c5cc72"]))


def scores(mdata, dataset, factors):
    from scenicplus.plotting.dotplot import heatmap_dotplot
    cfg = DATA[dataset]
    group = "scRNA_counts:" + cfg["group"]
    meta = mdata.uns[KEY]
    pos = meta.loc[meta["eRegulon_name"].str.endswith("_+/+", na=False)].copy()
    if dataset == "all":
        excluded = (HERE / "3C/exclude.txt").read_text().splitlines()
        pos = pos.loc[~pos["eRegulon_name"].isin(excluded)]
    else:
        pos = pos.loc[pos["TF"].isin(factors)]
    missing = set(factors) - set(pos["TF"])
    if missing:
        raise ValueError(f"{dataset}: missing direct +/+ TFs {sorted(missing)}")
    features = pos["eRegulon_name"].drop_duplicates().tolist()
    if dataset == "all" and set(pos["TF"]) != set(factors):
        raise ValueError(f"Check additional pooled TFs: {sorted(set(pos['TF']) - set(factors))}")
    plot = heatmap_dotplot(
        scplus_mudata=mdata, color_modality=GENE, size_modality=REGION,
        group_variable=group, eRegulon_metadata_key=KEY,
        color_feature_key="Gene_signature_name", size_feature_key="Region_signature_name",
        feature_name_key="eRegulon_name", sort_data_by=GENE,
        orientation="horizontal" if dataset == "all" else "vertical",
        figsize=(20, 6) if dataset == "all" else (10, 2.6),
        group_variable_order=cfg["order"], subset_feature_names=features)
    table = plot.data.copy()
    mapping = pos.set_index("eRegulon_name")["TF"].to_dict()
    table["TF"] = table["eRegulon_name"].astype(str).map(mapping)
    return matrices(table, group, factors, cfg["order"])


def matrices(table, group, factors, order):
    values = []
    for key in [GENE, REGION]:
        mat = table.pivot(index="TF", columns=group, values=key).reindex(index=factors, columns=order)
        if not np.isfinite(mat.to_numpy()).all():
            raise ValueError(f"Missing or non-finite {key} values. Check subtype and TF names.")
        values.append(mat)
    return values


def draw(panel, blocks, out):
    # Reformat the source plot as a vertical panel with a shared legend.
    step = 0.235
    height = sum(len(g) * step + 0.77 for g, _ in blocks.values()) + 1.2
    fig = plt.figure(figsize=(6.3, height))
    top = height - 0.4
    for dataset, (gene, region) in blocks.items():
        rows, cols = gene.shape
        left, width, h = 1.48 / 6.3, cols * step / 6.3, rows * step
        ax = fig.add_axes([left, (top-h)/height, width, h/height])
        image = ax.imshow(gene, cmap="RdYlBu_r", vmin=0, vmax=1, aspect="auto")
        y, x = np.indices(gene.shape)
        ax.scatter(x, y, s=6 + 82 * region.to_numpy().clip(0, 1), color="black", linewidths=0)
        ax.set_yticks(range(rows), gene.index, fontstyle="italic", fontsize=9)
        ax.set_xticks([])
        ax.tick_params(length=0)
        ax.set_frame_on(False)
        strip_y = top if panel == "3C" else top - h - 0.12
        strip = fig.add_axes([left, strip_y/height, width, 0.12/height])
        strip.imshow([range(cols)], cmap=ListedColormap([COLORS[c] for c in gene.columns]), aspect="auto")
        strip.axis("off")
        if dataset != "all":
            ax.set_title(dataset.replace("_", "–") + " PCW", loc="left", fontsize=10)
        top -= h + 0.77
    if panel != "3C":
        fig.text(0.03, 0.58, {"S4D": "MC", "S4E": "ISC/IDC"}[panel],
                 rotation=90, va="center", weight="bold")
    cax = fig.add_axes([0.57, 0.62/height, 0.33, 0.15/height])
    fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[0, .25, .5, .75, 1])
    cax.tick_params(labelsize=8)
    cax.set_title("Direct gene based AUC", fontsize=9)
    legend = fig.add_axes([0.13, 0.62/height, 0.35, 0.15/height])
    ticks = np.linspace(0, 1, 5)
    legend.scatter(ticks, np.zeros(5), s=6 + 82*ticks, color="black", linewidths=0)
    legend.set(xticks=ticks, yticks=[], xlim=(-.1, 1.1))
    legend.tick_params(labelsize=8, length=0)
    legend.set_frame_on(False)
    legend.set_title("Direct region based AUC", fontsize=9)
    fig.savefig(out / f"{panel}.pdf", bbox_inches="tight")
    plt.close(fig)


def render(panel, selection):
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    import mudata
    out = args.output / panel
    out.mkdir(parents=True, exist_ok=True)
    blocks = {}
    for dataset, factors in selection.items():
        file = args.work / dataset / "scplus_pipeline/Snakemake/scplusmdata.h5mu"
        blocks[dataset] = scores(mudata.read(str(file)), dataset, factors)
        for label, mat in zip(["Gene", "Region"], blocks[dataset]):
            mat.to_excel(out / f"{dataset}_{label}_AUC_matrix.xlsx")
    draw(panel, blocks, out)
