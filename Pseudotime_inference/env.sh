# Activate the required R and Python environments before running.
cd "$(dirname "${BASH_SOURCE[0]}")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=2
