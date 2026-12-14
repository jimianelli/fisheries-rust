#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
target="$PWD/catalog/sporc"
src=examples/sporc
files=(model.rs ad.rs tags.rs comps.rs bootstrap.sh run.sh prepare.R backend.R fit.R
       boundary.R verify.R reference.R benchmark.R derived.R export.R README.md LICENSE .gitignore)
(
  cd "$src"
  export COPYFILE_DISABLE=1
  tar -czf "$target/sporc-rust.tar.gz" "${files[@]}"
)
if [[ ${1:-} != --source-only ]]; then
  cp "$src"/results/public/{annual,boundary,checkpoints,components,fits,movement,parameters,timings}.csv "$target/"
  cp "$src"/results/public/metrics.json "$target/"
fi
