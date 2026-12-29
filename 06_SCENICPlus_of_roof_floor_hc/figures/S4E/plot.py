"""Figure S4E. ISC/IDC factors in manuscript display order."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import render

if __name__ == "__main__":
    render("S4E", {"10_11": ["SMAD3", "RFX3", "NFIB"],
                   "14": ["RB1", "NFIB"], "16_17": ["NFIX", "NFIB"]})
