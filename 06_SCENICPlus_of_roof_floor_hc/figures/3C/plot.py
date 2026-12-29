"""Figure 3C. Apply the final notebook exclusions and use the panel row order."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import render

order = """MEIS2 OTX1 OTX2 SIX2 FOXP2 LEF1 NR3C1 E2F3 E2F7 E2F8 FOXM1 EGR1 JUN
UBE2K MEIS1 PAX2 RAB18 SF1 CHD1 CHD2 MTF2 TCF12 NFIB NFIX EBF1 ISL1 MXI1
SOX5 SOX6 THRB EBF3 SOX13 SOX2 TCF7L1 TCF7L2 ZNF69 ATOH1 BARHL1 IRX2 LHX3
PBX1 POU4F3 RFX3 ZFHX2 ZNF441 ZSCAN30 EMX2 ETV5 GATA2 GATA3 IKZF2 NCOA1
NF1 NFE2L2 REST SOX4""".split()

if __name__ == "__main__":
    render("3C", {"all": order})
