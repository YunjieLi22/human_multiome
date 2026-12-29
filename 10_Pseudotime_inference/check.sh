#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ./env.sh
exec > logs/check.log 2>&1
Rscript qc/validate.R
find 06_Final_figures 02_SCORPIUS/{IHC,OHC}/trajectory \
     05_TF_curves/{IHC,OHC}/additional8 07_select/{IHC,OHC} \
     -type f \( -name '*.png' -o -name '*.pdf' \) | sort >qc/figure_index.txt
echo PASS
