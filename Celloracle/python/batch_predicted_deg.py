# CellOracle | Estimate predicted responses within each subtype across independent samples.
# Donor-level one-sample t tests with BH correction for predicted KO changes.
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp
from statsmodels.stats.multitest import multipletests

import argparse
import celloracle as co

parser = argparse.ArgumentParser(description="Summarize predicted responses by donor and subtype.")
parser.add_argument("--oracle", required=True)
parser.add_argument("--output", required=True)
parser.add_argument("--sample-col", required=True, help="Independent biological donor column")
args = parser.parse_args()
oracle = co.load_hdf5(args.oracle)
sample_col = args.sample_col
genes_to_simulate = ['MEIS2', 'OTX1', 'OTX2', 'SIX2', 'FOXP2', 'LEF1', 'NR3C1', 'PRDM6', 'TBL1XR1', 'E2F3', 'E2F7', 'E2F8', 'FOXM1', 'EGR1', 'JUN', 'UBE2K', 'ZNF529', 'MEIS1', 'PAX2', 'RAB18', 'SF1', 'CHD1', 'CHD2', 'KLF12', 'MEF2A', 'MTF2', 'TCF12', 'MYNN', 'NFIB', 'NFIX', 'EBF1', 'ISL1', 'MXI1', 'SOX5', 'SOX6', 'THRB', 'EBF3', 'SOX13', 'SOX2', 'TCF7L1', 'TCF7L2', 'ZNF69', 'ATOH1', 'BARHL1', 'IRX2', 'LHX3', 'PBX1', 'POU4F3', 'RFX3', 'ZFHX2', 'ZNF441', 'ZSCAN30', 'EMX2', 'ETV5', 'GATA2', 'GATA3', 'IKZF2', 'LIN28B', 'NCOA1', 'NF1', 'NFE2L2', 'REST', 'SOX4']
valid = sorted(set(genes_to_simulate) & set(oracle.adata.var_names)
               & set(oracle.all_regulatory_genes_in_TFdict)
               & set(oracle.active_regulatory_genes))
outdir = Path(args.output)
outdir.mkdir(parents=True, exist_ok=True)

adata = oracle.adata
if sample_col not in adata.obs or adata.obs[sample_col].isna().any():
    raise ValueError("The donor column must exist and have no missing values")

groups = adata.obs.groupby(["subtype_merge", sample_col], observed=True).indices

for tf in valid:
    oracle.simulate_shift(perturb_condition={tf: 0.0}, n_propagation=3)
    delta = adata.layers["delta_X"]  

    
    by_cluster = {}
    for (cl, donor), idx in groups.items():
        change = np.asarray(delta[idx, :].mean(axis=0)).ravel() / np.log(2)
        by_cluster.setdefault(cl, []).append(change)

    rows = []
    for cl, changes in by_cluster.items():
        x = np.stack(changes)  
        pval = np.full(x.shape[1], np.nan)
        fdr = np.full(x.shape[1], np.nan)

        # Each row represents one sample. Adjust across testable genes within this TF and subtype.
        if len(x) >= 2:
            testable = (np.ptp(x, axis=0) > 0) & (adata.var_names != tf)
            if testable.any():
                pval[testable] = ttest_1samp(x[:, testable], 0, axis=0).pvalue
                fdr[testable] = multipletests(pval[testable], method="fdr_bh")[1]

        rows.append(pd.DataFrame({
            "perturbed_TF": tf,
            "subtype_merge": cl,
            "gene": adata.var_names,
            "n_donors": len(x),
            "mean_predicted_log2_change": x.mean(axis=0),
            "pval": pval,
            "FDR": fdr,
        }))

    result = pd.concat(rows, ignore_index=True)
    result = result.loc[result["gene"] != tf].sort_values(["subtype_merge", "FDR"])
    result.to_csv(outdir / f"{tf}_response_by_subtype.csv", index=False)