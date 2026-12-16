#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
bash build.sh
Rscript --vanilla prior.R
Rscript --vanilla plot_prior.R
