#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
if [[ "$(uname -s)" == Darwin && -z "${RIDGE_CPU:-}" ]]; then
  RIDGE_CPU=$(sysctl -n machdep.cpu.brand_string 2>/dev/null || uname -m)
  export RIDGE_CPU
fi
bash build.sh
Rscript --vanilla benchmark.R
Rscript --vanilla profiles.R
