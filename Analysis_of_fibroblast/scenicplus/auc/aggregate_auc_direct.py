# Mesenchymal analysis | Summarize gene and region activity by mesenchymal subtype.
import os
import h5py
import numpy as np
import xlsxwriter

SOURCE = os.path.join(os.environ["SCENIC_OUT"], "scplusmdata.h5mu")
OUTPUT = os.path.join(os.environ["AUC_OUT"], "AUC_direct_by_subtype.xlsx")


def strings(dataset):
    return [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in dataset[:]]


labels = ["SERPINE2+ Fib", "CA10+ Fib", "NCAM2+ Fib", "SPP1+ Fib",
          "NRG1+ Fib", "GPM6A+ Fib", "THSD4+ Fib", "NDST4+ Fib", "GPC3+ Fib"]

with h5py.File(SOURCE, "r") as source, xlsxwriter.Workbook(OUTPUT) as workbook:
    obs = source["mod/scRNA_counts/obs"]
    cell_ids = strings(obs["_index"])
    categories = strings(obs["subtype/categories"])
    codes = obs["subtype/codes"][:]
    cell_subtype = dict(zip(cell_ids, (categories[c] if c >= 0 else None for c in codes)))
    subtypes = [f"Mesenchymal_{i}" for i in range(9)]
    metadata = source["uns/direct_e_regulon_metadata"]
    regulon_names = strings(metadata["eRegulon_name"])
    header = workbook.add_format({"bold": True, "border": 1})
    number = workbook.add_format({"num_format": "0.000000"})

    for modality, signature_key, sheet_name in [
        ("direct_gene_based_AUC", "Gene_signature_name", "Gene_direct"),
        ("direct_region_based_AUC", "Region_signature_name", "Region_direct"),
    ]:
        name_map = dict(zip(strings(metadata[signature_key]), regulon_names))
        group = source["mod"][modality]
        cells = strings(group["obs/Cell"])
        signatures = strings(group["var/_index"])
        names = [name_map[s] for s in signatures]
        groups = np.array([cell_subtype[c] for c in cells])
        matrix = group["X"]
        means = np.zeros((len(signatures), len(subtypes)))
        counts = np.zeros(len(subtypes), dtype=int)
        for start in range(0, len(cells), 1000):
            block = matrix[start:start + 1000, :]
            block_groups = groups[start:start + 1000]
            for j, subtype in enumerate(subtypes):
                mask = block_groups == subtype
                means[:, j] += block[mask].sum(axis=0)
                counts[j] += mask.sum()
        if np.any(counts == 0):
            raise ValueError("A subtype has no cells")
        # Pool cells across blocks before row-wise min-max scaling. Constant rows map to zero.
        means /= counts
        minimum = means.min(axis=1, keepdims=True)
        span = means.max(axis=1, keepdims=True) - minimum
        scaled = np.divide(means - minimum, span, out=np.zeros_like(means), where=span != 0)
        sheet = workbook.add_worksheet(sheet_name)
        sheet.write_row(0, 0, ["eRegulon_name", *labels], header)
        for i, name in enumerate(names):
            sheet.write(i + 1, 0, name)
            sheet.write_row(i + 1, 1, scaled[i].tolist(), number)
        sheet.set_column(0, 0, 28)
        sheet.set_column(1, len(labels), 17)
        sheet.freeze_panes(1, 1)
        print(f"{sheet_name}: {scaled.shape}", flush=True)
print(OUTPUT, flush=True)
