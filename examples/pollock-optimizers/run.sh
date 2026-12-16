#!/bin/sh
# Requires a separate pollock bridge workspace, including the reference fits.
set -eu
cd "$(dirname "$0")"
probe=${PMLAB:-"../../../rtmb-engine-probe"}
if ! test -f "$probe/fit-pm-blocks.R"; then
  echo "Set PMLAB to the matching rtmb-engine-probe checkout." >&2
  exit 1
fi
export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null
mkdir -p results .scratch
# Build exactly the bundled source for this run in an isolated R library.
mkdir -p .scratch/library
export R_LIBS="$PWD/.scratch/library${R_LIBS:+:$R_LIBS}"
R CMD INSTALL -l "$PWD/.scratch/library" ../../catalog/pollock-bridge/admbfmm_0.1.0.tar.gz
Rscript --vanilla -e 'stopifnot(as.character(packageVersion("admbfmm"))=="0.1.0")'
Rscript --vanilla compare.R "$probe" 4
Rscript --vanilla blocks/blocks.R "$probe" 4
Rscript --vanilla blocks/verify.R "$probe"
Rscript --vanilla verify.R "$probe"
