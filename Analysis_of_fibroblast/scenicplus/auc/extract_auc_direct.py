# Mesenchymal analysis | Export cell-level direct gene and region scores from SCENIC+.
import os
import h5py
import xlsxwriter

SOURCE = os.path.join(os.environ["SCENIC_OUT"], "AUCell_direct.h5mu")
OUTPUT = os.path.join(os.environ["AUC_OUT"], "AUC_direct.xlsx")


def read_names(dataset):
    return [value.decode("utf-8") if isinstance(value, bytes) else str(value)
            for value in dataset[:]]


with h5py.File(SOURCE, "r") as source, xlsxwriter.Workbook(
    OUTPUT, {"constant_memory": True}
) as workbook:
    for module, sheet_name in [
        ("Gene_based", "Gene_direct"),
        ("Region_based", "Region_direct"),
    ]:
        group = source["mod"][module]
        cells = read_names(group["obs/Cell"])
        names = read_names(group["var/_index"])
        matrix = group["X"]
        sheet = workbook.add_worksheet(sheet_name)
        sheet.write_row(0, 0, ["Cell", *names])
        for start in range(0, len(cells), 1000):
            values = matrix[start:start + 1000, :]
            for offset, row in enumerate(values):
                index = start + offset
                sheet.write_row(index + 1, 0, [cells[index], *row])
        sheet.freeze_panes(1, 1)
        print(f"{sheet_name}: {matrix.shape}", flush=True)
print(OUTPUT, flush=True)
