"""Build a paired MuData object for one REH subset."""
import numpy as np
import pandas as pd
from anndata import AnnData
from mudata import MuData
from scipy.io import mmread

V3 = ["pcw16", "pcw11", "pcw14"]
V4 = ["pcw16_2", "pcw16_3", "pcw17_1", "pcw17_2", "pcw14_2",
      "pcw14_3", "pcw14_4", "pcw11_2", "pcw11_3"]


def prepare(folder):
    cells = (folder / "barcodes.tsv").read_text().splitlines()
    obs = pd.read_csv(folder / "cell_metadata.csv", dtype=str).set_index("barcode")
    if not obs.index.is_unique or len(set(cells)) != len(cells) or set(cells) != set(obs.index):
        raise ValueError(f"{folder}: inconsistent barcodes")
    obs = obs.loc[cells].copy()
    obs["sample"] = obs.batch.map({**dict.fromkeys(V3, "v3"), **dict.fromkeys(V4, "v4")})
    if obs["sample"].isna().any():
        raise ValueError(f"Unmapped batches: {obs.loc[obs['sample'].isna(), 'batch'].unique()}")
    mods = {}
    for key, features in [("rna", "genes"), ("atac", "peaks")]:
        names = pd.Index((folder / f"{features}.tsv").read_text().splitlines())
        x = mmread(folder / f"{key}_counts.mtx").T.tocsr().astype(np.float32)
        if x.shape != (len(cells), len(names)) or not names.is_unique:
            raise ValueError(f"{folder}: inconsistent {key} matrix")
        if key == "atac":
            detected = np.asarray((x > 0).sum(axis=0)).ravel()
            order = np.argsort(detected)[::-1][:50000]
            x, names = x[:, order], names[order]
        if (x.sum(axis=1).A1 <= 0).any():
            raise ValueError(f"{folder}: cells with no retained {key} counts")
        mods[key] = AnnData(X=x, obs=obs.copy(), var=pd.DataFrame(index=names))
    data = MuData(mods)
    for col in obs:
        data.obs[col] = obs[col].reindex(data.obs_names)
    data.write_h5mu(folder / "input.h5mu")
    return data
