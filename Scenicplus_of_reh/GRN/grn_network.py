# SCENIC+ | Display direct eRegulons from a fitted MuData object for Figures 3D and S4C.
# The older S4B label below predates panel S4C. Keep figure4B as a legacy alias.
"""SCENIC+ direct regulatory network analysis and plotting.
Figure 3D / Figure S4C: TF-region-gene network visualization.
Input: a SCENIC+ MuData H5MU file supplied with --input.
Output: a PDF network plot and Excel network tables in --output.
Example: python scenicplus_network.py --input scplusmdata.h5mu --output results --figure figure3D
The default TFs and subtype follow the RMC1 example in the source notebook.
"""

import argparse
from copy import copy
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from adjustText import adjust_text
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.collections import PathCollection
import mudata as md
from pycisTopic.diff_features import find_highly_variable_features
from scenicplus.networks import (
    _get_log2fc_nx, create_nx_tables, create_nx_graph, plot_networkx,
)
from scenicplus.preprocessing.filtering import apply_std_filtering_to_eRegulons
from scenicplus.scenicplus_class import mudata_to_scenicplus


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--figure", choices=["figure3D", "figureS4C", "figure4B"], required=True)
    parser.add_argument("--subtype", default="RMC1")
    parser.add_argument("--tfs", nargs="+", default=["MEIS2", "OTX1", "OTX2"])
    args = parser.parse_args()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    # Filter eRegulons and retain direct TF annotations.
    mdata = md.read(args.input)
    apply_std_filtering_to_eRegulons(mdata)
    obj = mudata_to_scenicplus(mdata)
    if "subtype" not in obj.metadata_cell:
        labels = mdata.obs["scRNA_counts:subtype"].reindex(obj.metadata_cell.index)
        if labels.isna().any():
            raise ValueError("Check cell IDs before transferring network labels.")
        obj.metadata_cell["subtype"] = labels
    metadata = mdata.uns["e_regulon_metadata_filtered"]
    direct = metadata.loc[metadata["is_extended"].eq(False)].copy()
    selected = direct.loc[direct["TF"].isin(args.tfs)].copy()
    if selected.empty:
        raise ValueError("No direct relationships match the requested TFs.")

    # Identify variable genes and regions as in the source notebook.
    hvr = find_highly_variable_features(
        obj.to_df("ACC").loc[list(set(direct["Region"]))],
        n_top_features=2500, plot=False,
    )
    hvg = find_highly_variable_features(
        obj.to_df("EXP")[list(set(direct["Gene"]))].T,
        n_top_features=2500, plot=False,
    )

    # Calculate subtype-versus-rest log2 fold changes for network features.
    gene_features = sorted(set(selected["TF"]) | set(selected["Gene"]))
    region_features = sorted(set(selected["Region"]))
    work = copy(obj)
    work.X_EXP = obj.X_EXP.copy()
    gene_fc = _get_log2fc_nx(work, "subtype", gene_features, contrast="gene")
    work = copy(obj)
    acc = obj.X_ACC.to_numpy(copy=False)
    work.X_ACC = acc if np.issubdtype(acc.dtype, np.integer) else acc.copy()
    region_fc = _get_log2fc_nx(work, "subtype", region_features, contrast="region")
    del work, acc

    selected = selected.loc[
        selected["Gene"].isin(hvg) & selected["Region"].isin(hvr)
    ].copy()
    if selected.empty:
        raise ValueError("No relationships remain after variable-feature filtering.")

    # Assemble node tables and attach the requested subtype fold changes.
    network = create_nx_tables(
        SimpleNamespace(uns={"selected": selected}),
        eRegulon_metadata_key="selected",
        add_differential_gene_expression=False,
        add_differential_region_accessibility=False,
    )
    # The subtype selects node colors. Edge selection uses the TF list and variable features.
    fc_col = f"subtype_Log2FC_{args.subtype}"
    for kind in ["TF", "Gene"]:
        table = network["Node"][kind]
        table[fc_col] = gene_fc[fc_col].reindex(table.index)
    table = network["Node"]["Region"]
    table[fc_col] = region_fc[fc_col].reindex(table.index)

    label = args.subtype.replace("/", "_")
    stem = f"{args.figure}_{label}_network"
    with pd.ExcelWriter(out / f"{stem}.xlsx", engine="openpyxl") as writer:
        selected.to_excel(writer, sheet_name="Network", index=False)
        for kind in ["TF", "Gene", "Region"]:
            network["Node"][kind].to_excel(writer, sheet_name=kind)

    # Construct the TF-region-gene graph with fold-change and correlation colors.
    colors = dict(zip(args.tfs, ["Orange", "Purple", "Red", "Blue", "Yellow",
                                "Green", "Brown", "Pink", "Cyan", "Gray",
                                "Olive", "Teal", "Navy", "Gold", "Coral",
                                "Salmon", "Plum", "Lime", "Violet", "Black"]))
    graph, pos, _, _ = create_nx_graph(
        network,
        use_edge_tables=["TF2R", "R2G"],
        color_edge_by={
            "TF2R": {"variable": "TF", "category_color": colors},
            "R2G": {"variable": "rho_R2G", "continuous_color": "viridis",
                    "v_min": -1, "v_max": 1},
        },
        transparency_edge_by={
            "R2G": {"variable": "importance_R2G", "min_alpha": 0.1, "v_min": 0}
        },
        width_edge_by={
            "R2G": {"variable": "importance_R2G", "max_size": 1.5, "min_size": 1}
        },
        color_node_by={
            "TF": {"variable": "TF", "category_color": colors},
            "Gene": {"variable": fc_col, "continuous_color": "bwr",
                     "v_min": -2.5, "v_max": 2.5},
            "Region": {"variable": fc_col, "continuous_color": "viridis",
                       "v_min": -2.5, "v_max": 2.5},
        },
        transparency_node_by={},
        size_node_by={
            kind: {"variable": "fixed_size", "fixed_size": size}
            for kind, size in [("TF", 15), ("Gene", 10), ("Region", 4)]
        },
        shape_node_by={
            kind: {"variable": "fixed_shape", "fixed_shape": shape}
            for kind, shape in [("TF", "ellipse"), ("Gene", "ellipse"),
                                ("Region", "diamond")]
        },
        label_size_by={
            kind: {"variable": "fixed_label_size", "fixed_label_size": size}
            for kind, size in [("TF", 8), ("Gene", 5), ("Region", 0)]
        },
        layout="kamada_kawai_layout", scale_position_by=250,
    )

    # Draw nodes, labels, legends and color scales.
    plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(16, 12))
    ax = fig.add_axes([0.02, 0.05, 0.73, 0.90])
    plt.sca(ax)
    with patch.object(plt, "show"), patch.object(plt, "tight_layout"):
        plot_networkx(graph, pos)
    for collection in list(ax.collections):
        if isinstance(collection, PathCollection):
            collection.remove()
    for kind, marker in {"TF": "o", "Gene": "o", "Region": "D"}.items():
        nodes = [n for n in graph if graph.nodes[n]["group"] == kind]
        nx.draw_networkx_nodes(
            graph, pos, ax=ax, nodelist=nodes, node_shape=marker,
            node_color=[graph.nodes[n]["color"] for n in nodes],
            node_size=[graph.nodes[n]["size"] for n in nodes],
        )
    ax.set_axis_off()
    texts = [t for t in ax.texts if t.get_text() in graph.nodes]
    fig.canvas.draw()
    adjust_text(
        texts, ax=ax, x=[pos[n][0] for n in graph], y=[pos[n][1] for n in graph],
        expand=(1.15, 1.25), time_lim=5,
        arrowprops={"arrowstyle": "-", "color": "gray", "lw": 0.5},
    )
    handles = [
        Line2D([], [], marker="o", linestyle="None", markerfacecolor=color,
               markeredgecolor="black", markersize=10, label=tf)
        for tf, color in colors.items()
    ]
    for marker, label in [("o", "Target gene"), ("D", "Regulatory region")]:
        handles.append(Line2D([], [], marker=marker, linestyle="None",
                              markerfacecolor="lightgray", markeredgecolor="black",
                              markersize=7, label=label))
    fig.legend(handles=handles, title="TF colors / Node types", loc="upper left",
               bbox_to_anchor=(0.77, 0.94), frameon=False, fontsize=11)
    bars = [(f"GEX log2FC ({args.subtype} vs rest)", "bwr", -2.5, 2.5, 0.61),
            (f"ACC log2FC ({args.subtype} vs rest)", "viridis", -2.5, 2.5, 0.46),
            ("Region-gene correlation", "viridis", -1, 1, 0.31)]
    for title, cmap, low, high, bottom in bars:
        cax = fig.add_axes([0.79, bottom, 0.17, 0.018])
        bar = fig.colorbar(ScalarMappable(norm=Normalize(low, high), cmap=cmap),
                           cax=cax, orientation="horizontal")
        bar.set_ticks([low, 0, high])
        cax.set_title(title, fontsize=11, loc="left", pad=9)
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
