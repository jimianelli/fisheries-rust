#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
bash build.sh
Rscript --vanilla simulations.R
Rscript --vanilla simulation_summary.R
Rscript --vanilla check_simulations.R
Rscript --vanilla warm_start.R
Rscript --vanilla warm_summary.R
