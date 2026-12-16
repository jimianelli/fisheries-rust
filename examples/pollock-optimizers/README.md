# Rust FMM and nlminb on the EBS pollock bridge

[Read the comparison](https://jimianelli.github.io/fisheries-rust/pollock-bridge/#optimizers) · [R package source](../../pollock-bridge/admbfmm_0.1.0.tar.gz) · [R interface](admbfmm/R/admb_fmm.R) · [Rust crate](admbfmm/src/rust)

The 1,205-parameter fixed-effects fit took a median 5.12 seconds with Rust FMM and 7.04 seconds with `stats::nlminb()` using the same Rust likelihood. FMM finished first in all four pairs. The existing Newton solver took 3.99 seconds. Initial Hessian scaling brought both alternatives close to four seconds. The random-effects results varied with run order and system load. Each optimizer finished first in two of four pairs for both recruitment and five historical selectivity periods.

These are displaced starts near the archived fit. The comparison evaluates optimization speed and numerical agreement for the 1964–2024 bridge. It provides limited evidence about behavior from distant starts or on other models.

## Install and try the optimizer

Use R 4.1 or later with a C toolchain and Rust 1.83 or later, including Cargo on the search path. From the repository root, run

```sh
R CMD INSTALL pollock-bridge/admbfmm_0.1.0.tar.gz
```

To install directly from the [published archive](https://jimianelli.github.io/fisheries-rust/pollock-bridge/admbfmm_0.1.0.tar.gz), download it and run the same command with the downloaded path. The package builds offline. The Rust crate has no third-party dependencies. Use `cargo test --locked --offline` in `admbfmm/src/rust` for the native tests and example.

From the repository root, use [evaluate.R](evaluate.R) to time paired R searches. For a TMB or RTMB model, replace `make_model` with a function that constructs a fresh object containing `par`, `fn` and `gr`. Keep the data and initial parameters fixed.

```r
source("examples/pollock-optimizers/evaluate.R")
make_model <- function() {
  list(
    par = c(a = -1.2, b = 1),
    fn = function(x) (1 - x[1])^2 + 100 * (x[2] - x[1]^2)^2,
    gr = function(x) {
      d <- x[2] - x[1]^2
      c(-2 * (1 - x[1]) - 400 * x[1] * d, 200 * d)
    }
  )
}
x <- make_model()
fit <- admbfmm::admb_fmm(x$par, x$fn, x$gr)
fit[c("par", "convergence", "message", "max_gradient")]
z <- evaluate_fmm(make_model, repetitions = 4L)
z$summary
z$elapsed_ms
```

This helper alternates the order after one warmup per optimizer and times only the search. It independently checks the objective, gradient and numerical Hessian at each warmup solution. Set `hessian = FALSE` for large problems and check curvature with the model’s own Hessian. Inspect the returned gradient even when the optimizer reports success.

## Repeat the pollock fit with RTMB

[rtmb.R](rtmb.R) reproduces the fixed-effects RTMB comparison from the public [September 2025 bridge](https://github.com/jimianelli/rtmb_ebswp/tree/0427907f176b9aa251e6669746416b51d98b9347). Use a filesystem supporting Git symlinks. In addition to `admbfmm`, the tested setup uses R 4.6.2, RTMB 3.0, TMB 1.9.27, TMBhelper, here, jsonlite, patchwork, tidyverse and [ebswp](https://github.com/afsc-assessments/ebswp). R needs access to these libraries in a clean session. Run from the root of this repository.

```sh
git clone --no-checkout https://github.com/jimianelli/rtmb_ebswp.git ../rtmb_ebswp-bridge
git -C ../rtmb_ebswp-bridge switch --detach 0427907f176b9aa251e6669746416b51d98b9347
Rscript --vanilla examples/pollock-optimizers/rtmb.R ../rtmb_ebswp-bridge 4
```

The script checks [input hashes](results/upstream.sha256), reads the upstream configuration in its own R process, and verifies the starting objective and archived gradient. For each fit it records fresh likelihood, spawning biomass and catch calculations. It uses the same [search and refinement code](search.R) as the full experiment. Each fit must reach a maximum absolute gradient below 1e-6 and a positive-definite Hessian. It compares 2024 estimates and standard errors against [the bridge](../../pollock-bridge/benchmark.json). The output is `examples/pollock-optimizers/results/public-rtmb.csv`. Differences in computer load and software versions affect elapsed time.

## Reproduce the complete comparison with the bridge workspace

[run.sh](run.sh) builds the bundled R source in an isolated library and runs [compare.R](compare.R), the [five-period model](blocks/README.md) and [verification](verify.R). This route requires the separate `rtmb-engine-probe` and `laplace-prototype` directories alongside `fisheries-rust`, the bridge's R and C++ build dependencies, its `pm-example` files and the matching `results/pm-fit.rds`, `pm-laplace.rds` and `pm-blocks.rds`. [Input checksums](results/inputs-sha256.txt) identify the exact reference workspace. The public repository omits those saved fits and model inputs. The original numerical downloads are pinned in [the site manifest](results/site-sha256.txt) and [the five-period manifest](blocks/page-sha256.txt).

```sh
cd examples/pollock-optimizers
sh run.sh
```

The [Quarto section](../../catalog/pollock-bridge/_optimizers.qmd) renders from the four CSV files below. The site build needs neither the model workspace nor a refit.

- [Timings](../../pollock-bridge/optimizer-timings.csv) give elapsed seconds by stage. `solver` times the initial search. `optimize` includes any initial parameter scaling, original-scale checks and Newton corrections. `total` also includes model capture, setup, a fresh final Hessian, estimates and standard errors. Compilation and independent verification are separate. `fn` and `gr` count actual callbacks, while `reported_fn` and `reported_gr` are solver counters.
- [2024 quantities](../../pollock-bridge/optimizer-derived.csv) include each reference estimate and standard error. Biomass and catch are in thousand metric tons.
- [Numerical differences](../../pollock-bridge/optimizer-errors.csv) compare each solution with its matching archived fit.
- [Independent checks](../../pollock-bridge/optimizer-rtmb-check.csv) use fresh RTMB evaluations of the first round’s raw and refined solutions. The five-period checks include annual estimates and standard errors.

After verifying a new complete run, copy the CSV files from this directory and follow the [catalog build instructions](../../README.md).

```sh
for name in timings derived errors rtmb-check; do
  cp "results/$name.csv" "../../catalog/pollock-bridge/optimizer-$name.csv"
done
```

## Implementation and limits

The [ADMB 13.2 model driver](https://github.com/admb-project/admb/blob/dd6ccb3a46d44582455f76d9569b012918dc2338/src/nh99/xmodelm3.cpp#L471) selects [FMM](https://github.com/admb-project/admb/blob/dd6ccb3a46d44582455f76d9569b012918dc2338/src/df1b2-separable/df1b2qnm.cpp#L49) in the ordinary quasi-Newton path. The port implements the [line search and factored Hessian updates](https://github.com/admb-project/admb/blob/dd6ccb3a46d44582455f76d9569b012918dc2338/src/linad99/newfmin.cpp#L205) and uses the model defaults. The dense factor costs memory proportional to the square of the parameter count. Supply smooth, unconstrained objectives and accurate gradients. Use `nlminb()` for direct bounds. Parameter transformations, phases, penalties, automatic differentiation and random-effects integration belong to the caller.

This evaluation build uses a placeholder maintainer address. On Apple silicon, five Rust integration tests, one Rust documentation test and 32 R assertions passed. The Rust port reproduced all 64 recorded trial evaluations on three small C++ reference problems. `R CMD check` returned zero errors, one warning and zero notes. Its compiled-code check flagged the Rust standard library’s `abort` symbol. Fatal runtime errors can terminate the R process. The [ADMB license](admbfmm/inst/ADMB-LICENSE.txt) accompanies both the R and Rust sources.
