# CellOracle | Project simulated expression shifts onto the input UMAP.
# CellOracle TF knockout simulations and UMAP flow plots.
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co
from scipy.stats import ttest_ind

import argparse
from pathlib import Path

parser = argparse.ArgumentParser(description="Simulate TF knockout and plot embedding flows.")
parser.add_argument("--oracle", required=True)
parser.add_argument("--output", required=True)
args = parser.parse_args()
outdir = Path(args.output)
outdir.mkdir(parents=True, exist_ok=True)
oracle = co.load_hdf5(args.oracle)
cols_reh = dict(zip(
    ["RMC1", "RMC2", "RPC", "Mitotic RPC", "MPC",
     "MC", "SDC", "Mitotic FPC", "FPC", "ISC/IDC",
     "KOC", "MSDC", "RC", "OSC/HeC", "HC"],
    ["#ff9896", "#c49c94", "#99df8a", "#28a3ff", "#15becf",
     "#afc7e8", "#c4b0d5", "#1f76b3", "#ff7f0f", "#d72929",
     "#ab40fc", "#e377c3", "#b6bd61", "#ffbb78", "#289e67"]
))
oracle.update_cluster_colors(palette=cols_reh)

genes_to_simulate = ["MEIS2", "OTX1", "OTX2", "SIX2", "FOXP2", "LEF1", "NR3C1", "PRDM6",
    "TBL1XR1", "E2F3", "E2F7", "E2F8", "FOXM1", "EGR1", "JUN", "UBE2K",
    "ZNF529", "MEIS1", "PAX2", "RAB18", "SF1", "CHD1", "CHD2", "KLF12",
    "MEF2A", "MTF2", "TCF12", "MYNN", "NFIB", "NFIX", "EBF1", "ISL1",
    "MXI1", "SOX5", "SOX6", "THRB", "EBF3", "SOX13", "SOX2", "TCF7L1",
    "TCF7L2", "ZNF69", "ATOH1", "BARHL1", "IRX2", "LHX3", "PBX1",
    "POU4F3", "RFX3", "ZFHX2", "ZNF441", "ZSCAN30", "EMX2", "ETV5",
    "GATA2", "GATA3", "IKZF2", "LIN28B", "NCOA1", "NF1", "NFE2L2",
    "REST", "SOX4"]
genes_to_simulate = list(set(genes_to_simulate))
valid_genes = (
    set(oracle.adata.var_names)
    & set(oracle.all_regulatory_genes_in_TFdict)
    & set(oracle.active_regulatory_genes)
)

valid = [g for g in genes_to_simulate if g in valid_genes]
sample_col = "batch"       # Use a biological sample identifier
cluster_col = "subtype_merge"
min_cells = 30
top_n = 20
for gene in valid:
    # Setting the TF to zero models loss of expression over three propagation steps.
    oracle.simulate_shift(perturb_condition={gene: 0.0},
                  n_propagation=3)
    oracle.estimate_transition_prob(n_neighbors=200,
                                    knn_random=True,
                                    sampled_fraction=1)
    
    # Calculate embedding
    oracle.calculate_embedding_shift(sigma_corr=0.05)
    
    n_grid = 40 
    oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)
    oracle.suggest_mass_thresholds(n_suggestion=12)
    min_mass = 27
    oracle.calculate_mass_filter(min_mass=min_mass, plot=False)  
    
    
    # Use paired panels
    fig, axes = plt.subplots(1, 2, figsize=(12, 6))  # Equal panel widths
    
    # Show expression on UMAP
    sc.pl.umap(oracle.adata, color=[gene], layer="imputed_count", 
               use_raw=False, cmap="viridis", ax=axes[0], show=False)
    axes[0].set_title(f"{gene} expression", fontsize=10)
    # Show simulated flow
    oracle.plot_cluster_whole(ax=axes[1], s=20,
                              args={"lw": 0.3, "alpha":1,"rasterized": True})
    scale_simulation=20
    oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=axes[1], show_background=False,
                                        args={"edgecolors":"none"})
    axes[1].set_title(f"{gene} simulation", fontsize=10)
    
    # Save both panels as PDF
    fig.tight_layout()
    fig.savefig(outdir / f"{gene}_combined.pdf", dpi=400)
    plt.close(fig)
    
