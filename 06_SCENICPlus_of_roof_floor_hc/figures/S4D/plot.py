"""Figure S4D. MC factors in the two age groups shown in the panel."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import render

if __name__ == "__main__":
    render("S4D", {"14": ["ZNF207", "ZBTB16", "AFF4"],
                   "16_17": ["MITF", "ESRRG", "ESRRB", "MEIS2", "LMX1A"]})
