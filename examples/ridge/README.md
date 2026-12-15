# Ridge-corrected Laplace in RTMB and Rust

This example ports the single-effect and four-age fish-size models from [Kasper Kristensen's RTMB vignette](https://github.com/kaskr/RTMB/blob/b6a50132ab12d97dcac428bd7f2d4a43eaf7d218/RTMB/vignettes/RTMB-ridge_correct.rmd#L95-L364). The R reference and toy model adapt the vignette. The Rust port specializes the calculations to the sizes in that example. Distributed under GPL version 3, see LICENSE.

## Reproduce

Use a POSIX shell, stable rustc, and R with RTMB 3.0, TMB 1.9.27, digest and jsonlite available to `Rscript --vanilla`. RTMB must supply `ridge.correct` and the internal `Term` marker. The benchmark records the installed versions. The commit pins the example specification. It does not pin your local compiled R packages.

```sh
bash run.sh
```

The build uses the local CPU's instructions and treats warnings as errors. The shared library needs no Rust packages. The script compiles the model, runs Rust tests, simulates the counts, checks the toy and fish models, times the fits, and re-estimates the profiles. Outputs go under build/ and results/. To repeat just the benchmark after building, run `Rscript --vanilla benchmark.R` with the thread limits in run.sh. Set RIDGE_CPU to supply a hardware label if automatic detection is unavailable.

## Implementation

- reference.R uses the vignette's RTMB simulation with seed 123. It produces 2,658 fish across 1,093 occupied cells among 10,000. The R wrapper passes the same count matrix and the Poisson log-factorial constant to the native code.
- lib.rs solves for 400 log weights in 100 independent four-age blocks. For a count N, let x be the four age contributions, F their sum, and r = x/F. The count Hessian on the log weights is diag((F − N)r) + N rrᵀ. When F ≥ N this is already positive semidefinite. Otherwise spectral.rs replaces its negative eigenvalues with zero for the determinant. The original Hessian still controls the mode and its implicit derivative. The analytic gradient propagates through the positive part with divided differences. At an exact zero eigenvalue the derivative can depend on direction.
- backend.R supplies the same objective and gradient interface as RTMB. Both engines start with zero log weights and retain the best inner solution. fit.R tightens the inner gradient target to 1e−11 and disables TMB's early exit based on small changes over ten iterations. The outer nlminb starts at 1.4 times the generating vector on its fitted scale. Both corrected fits take one Newton step after nlminb. Two-sided differences of the gradient with step 1e−6 give the fixed-effect Hessian. Ordinary fits can stop at near-singular points, where rounding affects the apparent likelihood and derivatives. Do not use those estimates for inference.
- benchmark.R records eight alternating rounds after one discarded warm-up. fits.csv separates object construction, optimizer, checked fit including refinement and covariance, and total time. The ordinary rows report optimizer stops only. timings.csv gives steady-state wall time per objective and gradient pair in eight batches of ten. checks.csv records the tested inputs and maximum discrepancies. parameters.csv reports fitted-scale coefficients and local standard errors. modes.csv checks the original inner Hessian for each haul against RTMB. derivatives.csv checks native derivatives against centered differences of the objective. metrics.json records provenance and comparison errors.
- profile.R and profiles.R fix growth at 81 distinct values per method, with a common grid across engines. The centers round the vignette's reported fits to five decimals. The two sweeps each begin at the center. profiles.csv retains the center once and includes optimizer messages and numerical checks. Corrected nuisance fits use up to three additional Newton steps if needed. Ordinary failures remain visible.
- toy.R and toy.rs check the one-effect example using seed 1. toy.csv omits an interval of radius 0.001 about the ordinary singularity. toy-fit.csv gives the corrected minimum.

## Paired simulation study

Run the study separately from the single-data-set timing comparison. Install dplyr, tidyr and purrr in addition to the packages above. The default is four worker processes. Use RIDGE_WORKERS=1 for sequential execution or set another value up to 16.

```sh
bash run_simulations.sh
```

- simulate.rs draws 400 independent Gaussian log weights (mean 2 and SD 2) and 10,000 Poisson counts from the same size-at-age probabilities as the fitted model. Growth is 15, total mortality is 1 and the size SD per age is 4. The SplitMix64 counter gives each seed a disjoint block of inputs. Box–Muller normal draws and exact Poisson sampling by independent increments require no external libraries.
- simulations.R pairs seeds 260001–261000 across methods. Rust generates the data and evaluates the marginal objectives and gradients, including the inner Newton solve. R schedules the replicates, calls nlminb as in the original comparison, computes the fixed-effect Hessian and summarizes the results. Each fit starts with zero log weights and uses a new object. The main study starts all five fitted parameters at 1.4 times the generating vector. After inspecting extreme growth estimates we repeated both methods from 1.1 times the vector on the same data. These are separate results. Neither run substitutes estimates from the other.
- simulation_fit.R requires optimizer code zero, a reproducible objective (absolute difference below 1e−6), maximum absolute fixed-effect gradient below 1e−4 and inner gradient below 1e−8. The gradient must be finite, the five-by-five Hessian positive definite, its maximum absolute asymmetry below 1e−3, and all five standard errors finite and positive. Both methods use centered differences of analytic gradients with step 1e−6 and identical initial modes on each side. If the gradient is too large after code zero and the Hessian is usable, both methods allow up to three Newton updates that lower the gradient and preserve the objective to within 1e−7. The log keeps failed attempts, estimates and warning counts. Rejected nonfinite trial points can precede a valid fit. Passing these local checks cannot establish a global optimum or biological plausibility.
- simulation_summary.R reports signed mean error, root mean square error and coverage of nominal 95% Wald intervals from the inverse Hessian. The five fitted scales match parameters.csv. For sdrate and sdw, the two SD estimates and confidence limits are exponentiated before comparison. Accepted uses each method's own passing fits. Both uses only the paired intersection. Convergence and covering_per_attempt use all 1,000 attempts. Intervals for rates are Wilson 95% limits measuring Monte Carlo uncertainty. Monte Carlo standard errors use sample variation in the errors, squared errors (delta method for RMSE) and paired changes.
- check_simulations.R regenerates and verifies every data hash, checks the latent and Poisson moments with independent R formulas, and compares RTMB with Rust at the generating vector on four data sets under both methods. The two extreme corrected solutions are retained in all summaries for which they qualify.

The downloadable CSV files include sim-fits (primary), sim-start (sensitivity), sim-convergence (failure counts), sim-metrics (estimation results), sim-paired (corrected minus ordinary on shared fits), and sim-checks (RTMB validation). Rows in the full fit logs contain raw optimizer estimates (initial_), the final estimates, and standard errors (se_). Use passed to select estimates for inference. A SHA-256 digest of the serialized integer counts identifies the matched data.

## Using corrected estimates to start ordinary Laplace

The same simulation runner then executes warm_start.R and warm_summary.R. To rerun only the refits, use those two scripts in order with Rscript --vanilla after running simulations.R in the same build. Keep the same single-threaded BLAS settings as run_simulations.sh.

- warm_start.R pairs every dataset by ID, seed and count hash with the 1.4× run. It takes the five final fixed effects from the full-precision corrected fits in build/sim-fits.rds. It reproduces each corrected endpoint to recover the 400 log weights after any Newton updates. Fixed starts them at zero. Modes starts them at their corrected values. Both refits optimize the ordinary likelihood with a new object and re-solve the log weights at every evaluation. Only starting values carry over.
- warm-fits.csv records both ordinary attempts. The start_ columns hold the input vector and mode_start_norm gives the Euclidean norm of the initial log weights. The source field distinguishes a passing corrected fit, a finite vector from a failed fit used only for initialization, and the original 1.4× vector with zero log weights when the corrected fit returned no vector. All datasets stay in the denominator.
- warm-convergence.csv compares each strategy with the original ordinary result on the same dataset. The delta is the change in the fraction passing and delta_mcse is the standard error of the paired differences. RetryFixed and RetryModes retain each passing original result and take the specified refit only if the original failed. Those rows summarize decisions across 1,000 datasets, with diagnostics for the selected attempt.
- warm-metrics.csv reports signed bias, RMSE and 95% Wald coverage on each fitted scale. Accepted uses each strategy's passing fits. BothFixed and BothModes pair each new start separately with the original ordinary fit. AllFour requires all three ordinary starts and the corrected model to pass. The summaries use the public logs and check_fits.R verifies the convergence flags independently.

## Ordinary first, with ridge correction after failure

The simulation runner computes this rule in simulation_summary.R with fallback_summary.R. To regenerate just the summaries from the public logs, put sim-fits.csv and sim-start.csv in results/ and run `Rscript --vanilla simulation_summary.R` from this directory. Only the main 1.4× start supplies estimates for the rule.

- Each ID gets one decision. Use the original ordinary fit if it passed every numerical check. After an ordinary failure, use the original corrected fit if it passed. When both failed, retain the dataset as a failure with missing estimates. The selected fit supplies all five estimates and its own standard errors. The decision uses neither the true values nor the warm starts.
- fallback-fits.csv gives both pass flags, reasons, the choice and its diagnostics for every seed and count hash. The two underlying attempts are in sim-fits.csv. No method is selected for the rows marked Neither.
- fallback-metrics.csv compares ordinary alone, corrected alone and the fallback rule. Accepted uses each strategy's passing fits. Convergence and covering_per_attempt use all 1,000 datasets. Matched compares the rule and corrected fits on identical datasets where the corrected fit passed. Rescued isolates the corrected estimates used after ordinary failure. Coverage uses the selected fit's 95% Wald interval, with the same fitted scales and transformations as sim-metrics.csv. It measures how often the intervals covered after selection, with no adjustment for switching methods.
- fallback-paired.csv gives the rule minus corrected alone on the matched sample with paired Monte Carlo standard errors. The rule and ordinary alone agree by construction wherever ordinary passed. The same two extreme corrected fits remain in the rule's results.

## Retry ordinary Laplace before using the corrected fit

The simulation runner uses sequence_summary.R at the end of warm_summary.R. To rebuild the decisions and summaries from the existing Rust fits, place sim-fits.csv and warm-fits.csv in results/ and run `Rscript --vanilla warm_summary.R`. The scripts pair the fits by ID, seed and count hash and check each starting vector.

1. Keep the ordinary fit from the original 1.4× start if it passed.
2. Otherwise use the corrected estimates to start a fresh ordinary fit. Retry uses the five fixed effects and zero initial log weights. RetryHaul also initializes the 400 log weights at their fitted values. Each strategy gets one retry and solves for the random effects at every evaluation. A finite corrected endpoint may initialize a retry even if the corrected fit failed its checks. A missing vector makes the retry unavailable.
3. If the retry fails, keep the corrected fit only if it passed. Count any remaining dataset as a failure. Use all estimates and standard errors from the same selected fit.

The methods use the same convergence checks, interval definitions and summary_helpers.R calculations as the original study. The original warm-start analysis evaluated both retries on all datasets. This comparison uses a retry only after failure and ignores the repeated original start for the missing vector.

- sequence-fits.csv has one decision per dataset for each strategy. The method column identifies the strategy. The selected column identifies the original ordinary fit, ordinary retry, corrected fit or failure. The reasons record each stage, with no retry result when the first fit passed or the corrected vector was unavailable.
- sequence-metrics.csv compares Ordinary, Corrected, direct Fallback, Retry and RetryHaul. Accepted uses each strategy's passing fits for accuracy and all 1,000 attempts for convergence. ChangedRetry and ChangedRetryHaul restrict the comparison to datasets where a successful retry replaced a passing corrected estimate.
- sequence-paired.csv reports each retry strategy minus direct Fallback on common passing datasets, including paired Monte Carlo standard errors. The comparison uses the selected model's Wald intervals with no adjustment for selecting a model.
