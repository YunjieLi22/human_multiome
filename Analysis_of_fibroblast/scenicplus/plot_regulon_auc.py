# Mesenchymal analysis | Display selected activating direct regulons in Figure 5H.
from pathlib import Path
import argparse
parser = argparse.ArgumentParser()
parser.add_argument("--project", required=True)
parser.add_argument("--dataset", default="combined")
parser.add_argument("--output", required=True)
args = parser.parse_args()
out = Path(args.output)
out.mkdir(parents=True, exist_ok=True)

import h5py
import mudata as mu
from anndata.experimental import read_elem
from plotnine import element_blank, element_text, scale_x_discrete, theme, theme_minimal
from scenicplus.RSS import regulon_specificity_scores
from scenicplus.plotting.dotplot import heatmap_dotplot

# Use combined for the pooled analysis
dataset = args.dataset
project = Path(args.project)
path = project / "scenic" / dataset / "scenicplus_outs" / "scplusmdata.h5mu"

gene_auc = "direct_gene_based_AUC"
region_auc = "direct_region_based_AUC"
meta_key = "direct_e_regulon_metadata"

# Read only AUC scores and annotations
gene = mu.read(f"{path}/{gene_auc}")
region = mu.read(f"{path}/{region_auc}")[gene.obs_names, :].copy()

with h5py.File(path, "r") as f:
    obs = read_elem(f["mod/scRNA_counts/obs"])
    regulons = read_elem(f[f"uns/{meta_key}"])

mdata = mu.MuData({gene_auc: gene, region_auc: region})
subtype_col = "subtype" if "subtype" in obs.columns else "subtype_use"
mdata.obs["subtype"] = obs[subtype_col].reindex(mdata.obs_names)
assert mdata.obs["subtype"].notna().all(), "Missing subtype annotations for some AUC cells"

labels = dict(zip(
    [f"Mesenchymal_{i}" for i in range(9)],
    ["SERPINE2+ Fib", "CA10+ Fib", "NCAM2+ Fib", "SPP1+ Fib",
     "NRG1+ Fib", "GPM6A+ Fib", "THSD4+ Fib", "NDST4+ Fib", "GPC3+ Fib"],
))
mdata.uns[meta_key] = regulons



# Choose TFs
tf_list = [
    "SOX5", "RARB", "POU3F3", "LEF1", "GABPA", "ATF4", "DRAP1",
    "FOXC1", "ILF3", "MAZ", "SOX11", "ARID5B", "ATF3", "CEBPD",
    "EGR1", "JUN", "STAT3", "ETS1", "FLI1", "KLF7", "ZNF385D",
    "EBF1", "TCF7L2", "AHR", "ETV1", "MEF2A", "RFX3", "SMAD3",
    "TCF12", "TCF4", "ZBTB20", "RUNX2", "NFIX", "FOXP2", "ERG",
    "KLF3", "MAF", "NR3C1", "SOX9", "ZEB1", "BACH2", "FOSB",
    "FOXO3", "FOXP1", "KLF6", "MBNL2", "NFE2L2"
]

# Filter eRegulons
subtypes = [s for s in labels if s in mdata.obs["subtype"].unique()]

# selected = regulons.loc[
#     regulons["TF"].isin(tf_list), "eRegulon_name"
# ].drop_duplicates().tolist()

selected = regulons.loc[
    regulons["TF"].isin(tf_list)
    & regulons["eRegulon_name"].str.endswith("_+/+", na=False),
    "eRegulon_name"
].drop_duplicates().tolist()



# Average by subtype and scale each regulon to the unit interval
# Color encodes gene activity and size encodes region activity for the matched regulon.
p = heatmap_dotplot(
    scplus_mudata=mdata,
    color_modality=gene_auc,
    size_modality=region_auc,
    group_variable="subtype",
    eRegulon_metadata_key=meta_key,
    color_feature_key="Gene_signature_name",
    size_feature_key="Region_signature_name",
    feature_name_key="eRegulon_name",
    subset_feature_names=selected,
    sort_data_by=gene_auc,
    group_variable_order=subtypes,
    split_repressor_activator=False,
    orientation="vertical",
)

p = (
    p + scale_x_discrete(limits=subtypes, labels=labels)
    + theme_minimal(base_size=6,base_family="Arial")
    + theme(
        axis_text_x=element_text(rotation=45, ha="right"),
        axis_title=element_blank(),
        panel_grid=element_blank(),
        legend_key_size=7,
    )
)

import pandas as pd
from plotnine import aes, geom_tile, scale_y_discrete
from plotnine import scale_size_continuous



subtype_cols = dict(zip(
    [f"Mesenchymal_{i}" for i in range(9)],
    ["#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
     "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"],
))

# Preserve regulon order and reserve space for the color bar

shown = p.data["eRegulon_name"].dropna().unique()

pairs = regulons.loc[
    regulons["eRegulon_name"].isin(shown),
    ["TF", "eRegulon_name"],
].drop_duplicates()

# Reverse the order for the plotnine y-axis
regulon_order = [
    name
    for tf in tf_list
    for name in pairs.loc[pairs["TF"].eq(tf), "eRegulon_name"]
][::-1]

strip_row = "__subtype_strip__"

for s in subtypes:
    p = p + geom_tile(
        data=pd.DataFrame({"subtype": [s], "eRegulon_name": [strip_row]}),
        mapping=aes(
            x="subtype",
            y="eRegulon_name",
            width=1,
            height=0.4,
        ),
        fill=subtype_cols[s],
        inherit_aes=False,
        show_legend=False,
    )

p = p + scale_y_discrete(
    limits=[strip_row] + regulon_order,
    breaks=regulon_order,
)+ scale_size_continuous(range=(0.2, 1.5))

from plotnine import theme

cell_w_mm, cell_h_mm = 4, 2

fig = (p + theme(figure_size=(4, 3.5))).draw()
ax = fig.axes[0]

# Each tile spans one axis unit
# Include the color bar and margins in panel dimensions
x_span = abs(ax.get_xlim()[1] - ax.get_xlim()[0])
y_span = abs(ax.get_ylim()[1] - ax.get_ylim()[0])
panel_w = x_span * cell_w_mm / 25.4
panel_h = y_span * cell_h_mm / 25.4

# Allow plotnine to reposition labels and legends
for _ in range(3):
    fig.canvas.draw()
    box = ax.get_position()
    w, h = fig.get_size_inches()
    fig.set_size_inches(
        w * (1 - box.width) + panel_w,
        h * (1 - box.height) + panel_h,
        forward=False,
    )

# Fix panel dimensions before export
fig.canvas.draw()
box = ax.get_position()
w, h = fig.get_size_inches()
fig.set_layout_engine("none")
ax.set_position([box.x0, box.y0, panel_w / w, panel_h / h])



fig.savefig(out / f"{dataset}_AUC_dotplot.pdf", bbox_inches="tight")
fig.savefig(out / f"{dataset}_AUC_dotplot.svg", bbox_inches="tight")
p.data.to_csv(out / f"{dataset}_AUC_dotplot.csv", index=False)
