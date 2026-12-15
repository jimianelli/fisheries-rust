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
Rscript --vanilla multistart.R
Rscript --vanilla multistart_summary.R
Rscript --vanilla check_multistart.R
Rscript --vanilla multistart.R --positive
Rscript --vanilla multistart_summary.R --positive
Rscript --vanilla check_multistart.R --positive
Rscript --vanilla positive_example.R
Rscript --vanilla multistart.R --control
Rscript --vanilla multistart_summary.R --control
Rscript --vanilla multistart.R --bounded
Rscript --vanilla multistart_summary.R --bounded
Rscript --vanilla check_multistart.R --bounded
Rscript --vanilla multistart.R --ridge10
Rscript --vanilla ridge10_summary.R --ridge10
Rscript --vanilla check_multistart.R --ridge10
Rscript --vanilla retry10.R --bounded
Rscript --vanilla retry10_summary.R
Rscript --vanilla check_retry10.R --bounded
Rscript --vanilla retry10.R --allretry
Rscript --vanilla retry10_summary.R --allretry
Rscript --vanilla check_retry10.R --allretry
