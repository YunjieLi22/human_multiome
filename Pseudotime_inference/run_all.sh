#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ./env.sh
exec >logs/run_all.log 2>&1
Rscript 01_CCA/scripts/cca.R
Rscript 02_SCORPIUS/scripts/trajectory.R
if [[ "${REBUILD_ATAC_SCORES:-0}" == 1 ]]; then
 Rscript 03_RNA_GAS/scripts/signac.R
 Rscript 04_RNA_GAS_Motif/scripts/chromvar.R
fi
Rscript 03_RNA_GAS/scripts/bins.R
Rscript 03_RNA_GAS/scripts/markers.R
Rscript 04_RNA_GAS_Motif/scripts/differential.R
Rscript 04_RNA_GAS_Motif/scripts/agree.R
Rscript 03_RNA_GAS/scripts/matrices.R
Rscript 05_TF_curves/scripts/curves.R
Rscript 05_TF_curves/scripts/additional8.R
bash replot_all.sh
bash 07_select/run.sh
bash check.sh
