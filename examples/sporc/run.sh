#!/usr/bin/env bash
# Run from a POSIX terminal with Rscript, git and stable rustc available.
set -euo pipefail
cd "$(dirname "$0")"
mode=${1:-rust}
case "$mode" in
  rust|full) ;;
  *) echo 'Usage: bash run.sh [rust|full]' >&2; exit 2 ;;
esac
export SPORC_THREADS=${SPORC_THREADS:-8}
mkdir -p results
bash bootstrap.sh
rustc -V > results/compiler.txt
rustc --edition=2021 -C opt-level=3 -C target-cpu=native -D warnings \
  --crate-type=cdylib model.rs -o sporc.so
Rscript --no-init-file fit.R
Rscript --no-init-file boundary.R
Rscript --no-init-file verify.R
if [[ $mode == full ]]; then
  Rscript --no-init-file reference.R
  Rscript --no-init-file derived.R
  Rscript --no-init-file export.R
fi
