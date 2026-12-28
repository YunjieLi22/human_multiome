# Mesenchymal analysis | Select the requested TFs from subtype summaries while preserving the requested order.
import os
from openpyxl import load_workbook

path = os.path.join(os.environ["AUC_OUT"], "AUC_direct_by_subtype.xlsx")
tfs = """GABPA LEF1 POU3F3 RARB SOX5 ATF4 DRAP1 FOXC1 ILF3 MAZ SOX11
ARID5B ATF3 CEBPD EGR1 JUN STAT3 ETS1 FLI1 KLF7 ZNF385D EBF1 TCF7L2
AHR ETV1 MEF2A RFX3 SMAD3 TCF12 TCF4 ZBTB20 FOXP2 NFIX RUNX2 ERG
KLF3 MAF NR3C1 SOX9 ZEB1 BACH2 FOSB FOXO3 FOXP1 KLF6 MBNL2 NFE2L2""".split()

# Add selected sheets to the subtype workbook while retaining both full matrices.
workbook = load_workbook(path)
for source_name, new_name in [("Gene_direct", "Gene_selected"), ("Region_direct", "Region_selected")]:
    source = workbook[source_name]
    rows = list(source.values)
    lookup = {row[0]: row for row in rows[1:]}
    sheet = workbook.create_sheet(new_name)
    sheet.append(rows[0])
    missing = []
    for tf in tfs:
        name = f"{tf}_direct_+/+"
        if name in lookup:
            sheet.append(lookup[name])
        else:
            missing.append(name)
    sheet.freeze_panes = "B2"
    sheet.column_dimensions["A"].width = 28
    for column in "BCDEFGHIJ":
        sheet.column_dimensions[column].width = 17
    print(new_name, "rows:", sheet.max_row - 1, "missing:", missing)
workbook.save(path)
