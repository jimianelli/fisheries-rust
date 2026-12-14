#!/usr/bin/env bash
# Run from any directory. Supply an existing pinned checkout as the first argument.
set -euo pipefail
revision=8f5abcf2ac39e576bebf21b8b06a0a285d681273
src=${1:-${SPORC_SOURCE:-}}
if [[ -n "$src" ]]; then src=$(cd "$src" && pwd -P); fi
cd "$(dirname "$0")"
if [[ -z "$src" ]]; then
    if [[ -d upstream ]]; then
        src=upstream
    elif [[ -d ../sporc-upstream ]]; then
        src=../sporc-upstream
    else
        # Fetch the package, vignette and archived five-region fit only.
        mkdir upstream
        src=upstream
        git -C "$src" init -q
        git -C "$src" remote add origin https://github.com/chengmatt/SPoRC.git
        git -C "$src" sparse-checkout set --cone R data inst man vignettes dev/dev_output/5_Region_Model_Sablefish
        git -C "$src" fetch --depth=1 --filter=blob:none origin "$revision"
        git -C "$src" checkout --quiet --detach FETCH_HEAD
    fi
fi
export SPORC_SOURCE="$src"
if [[ "$(git -C "$src" rev-parse HEAD)" != "$revision" ]] ||
   [[ -n "$(git -C "$src" status --porcelain -- DESCRIPTION NAMESPACE R data inst vignettes)" ]]; then
    echo "Expected an unmodified SPoRC checkout at $revision. Existing files retained." >&2
    exit 1
fi

mkdir -p library
if [[ ! -d library/SPoRC ]]; then
    # Keep new R dependencies local to this example. Respect the user's R library.
    Rscript --no-init-file -e '
        .libPaths(c("library", .libPaths()))
        desc <- read.dcf(file.path(Sys.getenv("SPORC_SOURCE"), "DESCRIPTION"))
        deps <- unlist(strsplit(desc[1, c("Depends", "Imports")], ","))
        deps <- sub(" .*", "", trimws(deps))
        missing <- setdiff(c(deps, "digest", "jsonlite"), c("R", rownames(installed.packages())))
        if (length(missing)) install.packages(missing, lib = "library", repos = "https://cloud.r-project.org")
    '
    R_LIBS="$PWD/library${R_LIBS:+:$R_LIBS}" R CMD INSTALL --library="$PWD/library" "$src"
fi
Rscript --no-init-file prepare.R
