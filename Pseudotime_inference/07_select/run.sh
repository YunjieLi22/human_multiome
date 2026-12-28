#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source ./env.sh
cd 07_select
exec >run.log 2>&1
Rscript prepare.R
for l in IHC OHC;do
 Rscript $l/RNA_GAS_Motif/plot.R
 Rscript $l/TF_curves/plot_all.R
 Rscript $l/TF_curves/plot_individual.R
done
Rscript check.R
zip -qr ../07_select.zip IHC OHC genes.txt prepare.R check.R run.sh
unzip -tq ../07_select.zip
