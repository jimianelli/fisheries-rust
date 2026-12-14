# Alaska sablefish • SPoRC 1.1.1 in Rust

This is a case-specific port of Matthew Cheng and contributors' [five-region SPoRC vignette](https://chengmatt.github.io/SPoRC/articles/g_spatial_sablefish_case_study.html). [Upstream revision](https://github.com/chengmatt/SPoRC/tree/8f5abcf2ac39e576bebf21b8b06a0a285d681273) supplies model definitions, data, parameter maps and a separate archived fit. The translated code is distributed under GPL version 3. See LICENSE. The example is a computational comparison for 1960–2021.

## Run it

Use a terminal on macOS or Linux with Git, a recent R, and stable Rust (rustc 1.73 or newer) on PATH. Allow network access on the first run. Allow space for R packages and several GB of memory for the full RTMB run. Run from this directory.

```sh
bash run.sh rust
bash run.sh full
```

Choose either command. The first fits with Rust and checks the archived SPoRC results. The second includes the Rust fit, records fresh RTMB objective and reporting graphs, repeats optimization from the vignette starts and produces all comparison tables in `results/public/`. Set `SPORC_THREADS=4` before either command to use four Hessian workers. The default is eight. Use a command-line R session with fork support for the parallel RTMB comparison. Use one worker for serial calculations.

`bootstrap.sh` first checks for a pinned checkout in `upstream/` or `../sporc-upstream/`. Set `SPORC_SOURCE` to an absolute path to use another clean checkout at the same revision. Otherwise it fetches the public revision by sparse checkout, installs missing dependencies from CRAN, and installs SPoRC under `library/`. The other R packages use the active R libraries. See metrics.json in the published example for tested versions. The native library uses the Rust standard library alone. Rerun bootstrap after changing R versions in a fresh directory.

## How it works

1. `prepare.R` checks the vignette and data digests, executes the 12 original setup chunks and verifies the specific settings this port supports. It confirms three upstream setup defaults for fixed scales. The active regional fishing penalty uses SD 1. It saves the SPoRC input list, mapped start and a local native-endian binary of inputs. Each binary record has a 32-bit byte count, an ASCII key, a 32-bit value count and doubles in R column order. Keys beginning with `p.` hold parameters and `m.` gives the free index or zero for a fixed value. Generate these files locally and use them together.
2. `model.rs` implements population, movement, plus-group equilibrium, catch and survey equations and the objective. `ad.rs` records scalar derivatives and applies the reverse chain rule. `comps.rs` and `tags.rs` propagate analytic gradients into that tape. The output covers the objective, gradients, component totals, mature female biomass, recruitment, movement, reporting and tag dispersion. SPoRC's wider projection and reference point functions are outside this implementation.
3. `backend.R` loads the compiled library once per R process. After preparing the example, start a fresh R session in this directory and run the following commands to evaluate a vector without fitting.

```r
source("backend.R")
value <- evaluate(start)
c(nll = value$f, max_gradient = max(abs(value$g)))
value$parts
fit <- readRDS("results/fit.rds")
matrix(fit$v$movement[1:25], 5, 5)
```

4. `fit.R` uses R's nlminb and up to five Newton corrections. Rust computes exact first derivatives and central differences of gradients and derived quantities at steps of 0.00001. The inverse of the symmetrized Hessian gives parameter covariance. Annual totals include covariance across regions. Each fit must finish with a positive-definite Hessian and a maximum absolute gradient below 0.0001. Inspect the initial optimizer message and final checks separately. `boundary.R` varies the weakly identified female trawl peak while holding the other parameters fixed. Its huge log-scale standard error warrants caution.
5. `verify.R` checks the archived development report at the original estimates, compares the fresh Rust fit and verifies four directional derivatives. `reference.R` and `benchmark.R` evaluate three common points, time 80 paired calls per engine and fit the original SPoRC objective independently. `derived.R` differentiates the original RTMB ADREPORT outputs and propagates their uncertainty. `export.R` checks the comparisons again and exports the tables.

## Reproduction details

The example fits both recruitment and fishing deviations as penalized parameters, with random = NULL. The omitted year in Movement_prior leaves a constant Dirichlet normalizer. The terminal tag cohorts use R's descending 2:1 sequence. This port preserves both details, along with the unit offset per catch term. See [the upstream equations](https://github.com/chengmatt/SPoRC/blob/8f5abcf2ac39e576bebf21b8b06a0a285d681273/R/SPoRC_rtmb.R) and the [Fisheries Rust write-up](https://jimianelli.github.io/fisheries-rust/sporc/). Changing the vignette or data requires reviewing all native specializations and rerunning the independent checks.
