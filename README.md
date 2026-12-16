# Rust for fisheries models

[Open the wiki](https://github.com/jimianelli/fisheries-rust/wiki) · [Development tracker](https://github.com/jimianelli/fisheries-rust/wiki/Development-tracker) · [Working in Rust](https://github.com/jimianelli/fisheries-rust/wiki/Working-in-Rust)

The wiki brings together [sdmRust](https://github.com/jimianelli/fisheries-rust/wiki/sdmRust) for spatial survey indices, [RuSSt](https://github.com/jimianelli/fisheries-rust/wiki/RuSSt) for Stock Synthesis assessments, [pRUStAM](https://github.com/jimianelli/fisheries-rust/wiki/pRUStAM) for the eastern Bering Sea pollock assessment, and [rustan](https://github.com/jimianelli/fisheries-rust/wiki/rustan) for sparse Hamiltonian sampling. Each project page identifies the revision reviewed, the comparison model, the quantities checked, and an example to run.

## Project catalog

The [rustan comparison](https://jimianelli.github.io/rustan/) uses two simulated fisheries examples to measure the effect of sparsity on Hamiltonian sampling. The [catalog tile](https://jimianelli.github.io/fisheries-rust/#rustan) reads four paired chains per example from [a timing extract](catalog/rustan-times.csv). To refresh it after [rerunning the comparison](https://github.com/jimianelli/rustan#reproduce), follow the R block near the start of [the catalog source](catalog/index.qmd), then render the catalog and copy the landing page as below.

The [ridge-corrected Laplace example](https://jimianelli.github.io/fisheries-rust/ridge/) compares RTMB and [native Rust](examples/ridge/README.md) on a simulated fish-size distribution. Refresh its two profiles, checks and timings from the repository root. The catalog tile reads the fit times and results from 1,000 paired simulations directly. The [problem, equations and conclusion](https://jimianelli.github.io/fisheries-rust/ridge/#example) explain how overlapping size distributions affect growth estimates. The simulation runner compares [ordinary retries from every passing bounded ridge fit](https://jimianelli.github.io/fisheries-rust/ridge/#allretry), [an ordinary retry from the best bounded ridge fit](https://jimianelli.github.io/fisheries-rust/ridge/#retry10), [ten ordinary and ten ridge starts under both limits](https://jimianelli.github.io/fisheries-rust/ridge/#ridge10), [ten starts with positive mortality and growth from 10 to 20](https://jimianelli.github.io/fisheries-rust/ridge/#bounded), [ten starts with positive mortality](https://jimianelli.github.io/fisheries-rust/ridge/#positive), [ten ordinary starts with ridge fallback](https://jimianelli.github.io/fisheries-rust/ridge/#multistart), [retrying ordinary Laplace before accepting a corrected fit](https://jimianelli.github.io/fisheries-rust/ridge/#retry), [ordinary Laplace with ridge correction after failure](https://jimianelli.github.io/fisheries-rust/ridge/#fallback) and [corrected starting values for ordinary Laplace](https://jimianelli.github.io/fisheries-rust/ridge/#warm-start) using the same count matrices. The [prior comparison after Figure 8](https://jimianelli.github.io/fisheries-rust/ridge/#theta-prior) uses the four-measurement example. Its runner also needs ggplot2, dplyr, tidyr, patchwork and ragg. Each study can be refreshed independently when the other results are already available in examples/ridge/results/.

```sh
bash examples/ridge/run.sh
bash examples/ridge/run_prior.sh
bash examples/ridge/run_simulations.sh
bash scripts/package_ridge.sh
quarto render catalog
cp catalog/_site/index.html index.html
mkdir -p ridge
cp catalog/_site/ridge/{index.html,*.csv,metrics.json,theta-prior.png,ridge-rust.tar.gz} ridge/
```

The [SPoRC sablefish example](https://jimianelli.github.io/fisheries-rust/sporc/) includes a [native Rust backend](examples/sporc/README.md). To refresh its estimates and timed comparison, run `bash run.sh full` inside `examples/sporc`. From the repository root, run `bash scripts/package_sporc.sh` to update the source archive and copy the verified tables. Render with `quarto render catalog`. Copy `catalog/_site/index.html` to `index.html` and the contents of `catalog/_site/sporc/` to `sporc/`. Keep the article in `catalog/sporc/index.qmd` and its chart functions in `catalog/sporc/figures.R`.

[Open the catalog](https://jimianelli.github.io/fisheries-rust/). It links to public project documentation and worked examples. The wiki remains the place for detailed development notes.

Edit the entries in `catalog/index.qmd` and the pollock bridge case study in `catalog/pollock-bridge/index.qmd`. The case study reads checked fixed-effect results from `benchmark.json` and the Laplace fits and annual age-1 estimates from `recruitment.json`. Rendering uses the R packages jsonlite, dplyr, tidyr, gt, ggplot2, ggthemes and knitr.

The [pollock optimizer comparison](https://jimianelli.github.io/fisheries-rust/pollock-bridge/#optimizers) measures Rust FMM, R’s `nlminb()` and the original Newton reference. [Install the R package and repeat the RTMB comparison](examples/pollock-optimizers/README.md) from the pinned public model. The Quarto section reads four checked CSV files, so rendering requires only the reporting packages above.

To refresh the summaries with the standalone pollock runners, use the following commands from this repository. Four rounds rotate RTMB, Rust with gradient differences, and direct Rust derivatives using one and eight workers. The script checks the independent RTMB standard errors against the same saved run. The bundled JSON and CSV files suffice for rendering.

```sh
Rscript --vanilla scripts/summarize_pollock.R ../rtmb-engine-probe/results/pm-fit.rds
Rscript --vanilla ../rtmb-engine-probe/fit-pm-laplace.R ../rtmb-engine-probe/results/pm-laplace.rds 4 8
Rscript --vanilla ../rtmb-engine-probe/check-pm-laplace.R ../rtmb-engine-probe/results/pm-laplace.rds ../rtmb-engine-probe/results/pm-laplace-check.rds
Rscript --vanilla scripts/summarize_recruitment.R ../rtmb-engine-probe/results/pm-laplace.rds ../rtmb-engine-probe/results/pm-fit.rds ../rtmb-engine-probe/results/pm-laplace-check.rds
```

To update the joint recruitment and fishing mortality comparison, run the following after the recruitment-only fits. The first command times the archived specification. The last fit estimates both overall log levels separately and integrates centered deviations.

```sh
Rscript --vanilla ../rtmb-engine-probe/fit-pm-laplace.R ../rtmb-engine-probe/results/pm-both.rds 4 8 both
Rscript --vanilla ../rtmb-engine-probe/check-pm-both.R ../rtmb-engine-probe/results/pm-both.rds ../rtmb-engine-probe/results/pm-both-check.rds
Rscript --vanilla ../rtmb-engine-probe/fit-pm-centered.R ../rtmb-engine-probe/results/pm-centered.rds 8
Rscript --vanilla scripts/summarize_joint.R ../rtmb-engine-probe/results/pm-both.rds ../rtmb-engine-probe/results/pm-both-check.rds ../rtmb-engine-probe/results/pm-laplace.rds ../rtmb-engine-probe/results/pm-centered.rds
```

The joint write-up is in `catalog/pollock-bridge/_joint.qmd`. It reads `joint.json` and `annual-recruitment-f.csv` through the setup in the parent QMD.

The centered variance analysis in `_variances.qmd` reads `variances.json` and `estimated-annual.csv`. Run the four matched rounds, then verify both reporting tapes and profile the variance components. Only the first step contributes to the timing table. The export checks that the verification and profile files match the saved fits by SHA-256. The profile code expects the fitted F variance at the zero boundary in this example.

```sh
Rscript --vanilla ../rtmb-engine-probe/fit-pm-variances.R ../rtmb-engine-probe/results/pm-variances.rds 4 8
Rscript --vanilla ../rtmb-engine-probe/check-pm-variances.R ../rtmb-engine-probe/results/pm-variances.rds ../rtmb-engine-probe/results/pm-variance-check.rds
Rscript --vanilla ../rtmb-engine-probe/profile-pm-variances.R ../rtmb-engine-probe/results/pm-variances.rds ../rtmb-engine-probe/results/pm-profiles.rds
Rscript --vanilla scripts/summarize_variances.R ../rtmb-engine-probe/results/pm-variances.rds ../rtmb-engine-probe/results/pm-variance-check.rds ../rtmb-engine-probe/results/pm-profiles.rds ../rtmb-engine-probe/results/pm-centered.rds
```

Fit the centered model with one estimated fishery selectivity curve across years. Check the annual quantities, profile both variances and refit the exact zero F variance case. The export also uses the time-varying fit above.

```sh
Rscript --vanilla ../rtmb-engine-probe/fit-pm-constant.R ../rtmb-engine-probe/results/pm-constant.rds 4 8
Rscript --vanilla ../rtmb-engine-probe/check-pm-constant.R ../rtmb-engine-probe/results/pm-constant.rds ../rtmb-engine-probe/results/pm-constant-check.rds
Rscript --vanilla ../rtmb-engine-probe/profile-pm-constant.R ../rtmb-engine-probe/results/pm-constant.rds ../rtmb-engine-probe/results/pm-constant-profiles.rds
Rscript --vanilla ../rtmb-engine-probe/check-pm-constant-zero.R ../rtmb-engine-probe/results/pm-constant.rds ../rtmb-engine-probe/results/pm-constant-zero.rds
Rscript --vanilla scripts/summarize_constant.R ../rtmb-engine-probe/results/pm-constant.rds ../rtmb-engine-probe/results/pm-constant-check.rds ../rtmb-engine-probe/results/pm-constant-profiles.rds ../rtmb-engine-probe/results/pm-constant-zero.rds ../rtmb-engine-probe/results/pm-variances.rds
```

Run the five-period comparison and the separate 1991 split. The nested-model check also uses the common curve fitted above. The summary script verifies the source fits, convergence, uncertainty checks, profile endpoints and exact zero-variance test before exporting the public tables.

```sh
Rscript --vanilla ../rtmb-engine-probe/fit-pm-blocks.R ../rtmb-engine-probe/results/pm-blocks.rds 4 8
Rscript --vanilla ../rtmb-engine-probe/fit-pm-blocks.R ../rtmb-engine-probe/results/pm-split.rds 2 8 1964,1991
Rscript --vanilla ../rtmb-engine-probe/check-pm-blocks.R ../rtmb-engine-probe/results/pm-blocks.rds ../rtmb-engine-probe/results/pm-blocks-check.rds
Rscript --vanilla ../rtmb-engine-probe/check-pm-blocks.R ../rtmb-engine-probe/results/pm-split.rds ../rtmb-engine-probe/results/pm-split-check.rds
Rscript --vanilla ../rtmb-engine-probe/profile-pm-constant.R ../rtmb-engine-probe/results/pm-blocks.rds ../rtmb-engine-probe/results/pm-blocks-profiles.rds
Rscript --vanilla ../rtmb-engine-probe/check-pm-constant-zero.R ../rtmb-engine-probe/results/pm-blocks.rds ../rtmb-engine-probe/results/pm-blocks-zero.rds
Rscript --vanilla ../rtmb-engine-probe/check-pm-blocks-nesting.R ../rtmb-engine-probe/results/pm-constant.rds ../rtmb-engine-probe/results/pm-split.rds ../rtmb-engine-probe/results/pm-blocks.rds ../rtmb-engine-probe/results/pm-blocks-nesting.rds
Rscript --vanilla scripts/summarize_blocks.R ../rtmb-engine-probe/results
```

Render and stage the site files together.

```sh
quarto render catalog
cp catalog/_site/index.html index.html
cp catalog/_site/pollock-bridge/index.html pollock-bridge/index.html
cp catalog/_site/pollock-bridge/{admbfmm_0.1.0.tar.gz,optimizer-*.csv} pollock-bridge/
cp catalog/pollock-bridge/benchmark.json pollock-bridge/benchmark.json
cp catalog/pollock-bridge/recruitment.json pollock-bridge/recruitment.json
cp catalog/pollock-bridge/joint.json catalog/pollock-bridge/annual-recruitment-f.csv pollock-bridge/
cp catalog/pollock-bridge/variances.json catalog/pollock-bridge/estimated-annual.csv pollock-bridge/
cp catalog/pollock-bridge/constant.json catalog/pollock-bridge/constant-annual.csv catalog/pollock-bridge/constant-curve.csv pollock-bridge/
cp catalog/pollock-bridge/blocks.json catalog/pollock-bridge/blocks-annual.csv catalog/pollock-bridge/blocks-curves.csv catalog/pollock-bridge/blocks-fixed.csv pollock-bridge/
open index.html
```

GitHub Pages serves the root of `main`. Commit the Quarto sources and generated HTML together when publishing an update. When refreshing the separately rendered JJM report, pass `--include-before-body` with the absolute path to `catalog/return-tab.html` before copying the rendered file to `jjm/index.html`.

## Refresh the development tracker

The tracker's activity links always open the current GitHub records. To publish a new dated snapshot of commits, open work, and releases, use Python 3, Git, and a GitHub CLI session with read access to the four projects and write access to this wiki.

Clone the two repositories alongside each other once.

```sh
gh repo clone jimianelli/fisheries-rust
git clone https://github.com/jimianelli/fisheries-rust.wiki.git
```

From the parent directory, refresh and review the change.

```sh
git -C fisheries-rust pull --ff-only
git -C fisheries-rust.wiki pull --ff-only
python3 fisheries-rust/scripts/refresh_tracker.py fisheries-rust.wiki
git -C fisheries-rust.wiki diff -- Development-tracker.md
```

To publish the reviewed change, run the following commands.

```sh
git -C fisheries-rust.wiki add Development-tracker.md
git -C fisheries-rust.wiki commit -m "Refresh project activity"
git -C fisheries-rust.wiki push
```

Edit the scientific summaries directly in the Wiki tab. When reviewing new results, update the project page's review date, pinned evidence, and comparison link together. GitHub keeps the previous versions in each page's history.
