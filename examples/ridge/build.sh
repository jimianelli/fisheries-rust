#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
if ! command -v rustc >/dev/null; then
  # Some installations have a stable toolchain without the rustup shims.
  for compiler in "${RUSTUP_HOME:-$HOME/.rustup}"/toolchains/stable-*/bin/rustc; do
    if [[ -x "$compiler" ]]; then
      export PATH="$(dirname "$compiler"):$PATH"
      break
    fi
  done
fi
rustc -V | tee build/compiler.txt
flags=(--edition=2021 -C opt-level=3 -C target-cpu=native -D warnings)
rustc "${flags[@]}" --test lib.rs -o build/tests
build/tests
rustc "${flags[@]}" --crate-type=cdylib lib.rs -o build/ridge.so
