#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ./env.sh
exec > logs/replot.log 2>&1
for l in IHC OHC; do
 for s in 0[12]*/$l/plot*.R 02_SCORPIUS/$l/trajectory/plot.R \
          03*/$l/*/plot.R 04*/$l/plot.R 05*/$l/plot*.R 05_TF_curves/$l/additional8/plot.R; do
  echo "$s"; Rscript "$s"
 done
 dest=06_Final_figures/$l
 mkdir -p $dest/individual_TFs
 cp 0[1245]*/$l/*.{pdf,png} 03*/$l/*/*.{pdf,png} $dest/
 cp 05*/$l/individual_TFs/*.{pdf,png} $dest/individual_TFs/
done
