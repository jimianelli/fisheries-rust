# Ridge-corrected Laplace in RTMB and Rust

This example ports the single-effect and four-age fish-size models from [Kasper Kristensen's RTMB vignette](https://github.com/kaskr/RTMB/blob/b6a50132ab12d97dcac428bd7f2d4a43eaf7d218/RTMB/vignettes/RTMB-ridge_correct.rmd#L95-L364). The R reference and toy model adapt the vignette. The Rust port specializes the calculations to the sizes in that example. Distributed under GPL version 3, see LICENSE.

## Reproduce the prior comparison after Figure 8

Run `bash run_prior.sh` with stable Rust and R. Install RTMB, TMB, ggplot2, dplyr, tidyr, patchwork and ragg. The script builds and tests the native library, checks the original 243 points per method against RTMB, and regenerates the plot and four CSVs in `results/`. It runs independently of the fish simulations.

* `prior-observations.csv` contains the four measurements from seed 1.
* `prior-profiles.csv` contains the Rust ordinary and ridge-corrected curves, direct numerical integration over both signs of the random effect, and the half-t penalty on observation SD θ (3 degrees of freedom, scale 2.5). Add the penalty to each curve to reproduce `theta-prior.png`.
* `prior-approach.csv` follows the curves toward the point where the modes merge. Distance is measured from above in units of θ.
* `prior-modes.csv` reports continuous corrected and directly integrated optima on [0.4, 10], convergence codes, absolute gradients and curvature. For ordinary Laplace, `grid_ordinary` gives the best point on the original grid. The objective falls without bound closer to the singularity. Penalties are relative to their limit at zero, so compare values within each curve.

The checks in `prior.R` compare quadrature at the singularity with the analytic quartic integral, verify the penalty against the Student t density and test the finite optima. The extra priors are a half-Cauchy (scale 2.5) and a tighter half-t (3 degrees of freedom, scale 0.5).

## Reproduce the timing study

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

## Multiple starts with ridge correction as a fallback

The multistart scripts in run_simulations.sh test ten ordinary starts per dataset. The first two use 1.4 and 1.1 times the generating vector on the fitted scale. Eight additional fixed combinations each use one of eight levels per parameter, in different orders across parameters. The complete design is in start_vectors.R and multistart-starts.csv. Each start uses zero initial log weights and a fresh model. The same optimizer, refinement, gradient, Hessian and standard-error checks apply throughout.

- multistart.R regenerates every count hash and verifies both earlier ordinary fits against the original full-precision records. It runs all ten fits even after a success. Among passing ordinary fits, the lowest final negative log likelihood wins. An exact tie goes to the earlier start. The full-precision ranking precedes CSV export. multistart-attempts.csv retains all 10,000 attempts, failures, warnings, final NLLs with 17 significant digits, their exact hexadecimal floating-point representations (nll_hex) and ranks for passing fits. The hexadecimal column preserves very small differences when reading the CSV in R.
- multistart_summary.R selects a complete fit and its own standard errors. If every ordinary start fails, the original 1.4× ridge-corrected fit is used only if it passed. Corrected and ordinary objective values never compete. The summary can be rebuilt from multistart-attempts.csv, sim-fits.csv and sequence-fits.csv in results/. The 1.4 start_factor in summaries identifies the reference run and fallback. The winning ordinary start has its own index.
- multistart-fits.csv records one decision per dataset. For ordinary selections, nll_improvement is the first passing NLL minus the minimum. The report uses 0.000001 only to describe small differences. multistart-path.csv shows what each cumulative prefix of the fixed start order would have returned with the same corrected fallback. The order matters for these intermediate results.
- multistart-metrics.csv includes the earlier policies, BestOrdinary (best of ten before fallback), First (first passing start, then fallback) and Multi (minimum passing NLL, then fallback). Accepted uses each strategy's passing fits. Matched uses the shared successes of Multi and the prior three-step Retry. Convergence uses all datasets, including failures. multistart-paired.csv reports Multi minus each reference on common successes with paired Monte Carlo standard errors.
- check_multistart.R re-evaluates the four largest selected growth errors in RTMB and Rust at the full-precision fitted parameters. multistart-checks.csv gives the likelihood, gradient and standard-error checks. This diagnostic keeps all estimates in the comparison, including biologically implausible values.

## Repeating the ten starts with positive mortality

The runner calls multistart.R, multistart_summary.R and check_multistart.R again with `--positive`. Both runs share the exact vectors in start_vectors.R. All data come from the original seeds. Each regenerated count matrix must match its SHA-256 digest.

- The optimizer constrains total mortality Z to be at least 1e−8 on its original scale. The other parameters retain their original domains. We classify stops on that boundary as failures because the two-sided uncertainty check requires an interior fit. The Newton refinement stays inside the bound and the centered difference step for Z shrinks if needed. The 95% Wald intervals retain the original scale.
- positive-attempts.csv contains all 10,000 ordinary fits plus a separate corrected fit at start 1 for every dataset. The same bound and acceptance checks apply to both methods. Only passing ordinary fits receive a rank. positive-fits.csv selects the lowest checked ordinary NLL or, if all ten fail, the passing corrected fit. The selected fit supplies its own estimates and standard errors. A failed dataset remains in the convergence denominator.
- positive-path.csv reports results after each prefix of the original start order with bounded fallback. positive-metrics.csv compares Positive (bounded rule), Multi (original rule), BestPositive (bounded ordinary only), PositiveRidge (bounded corrected only) and Retry (earlier unbounded retry). Accepted uses each strategy's own successes. Matched compares the two ten-start rules on their shared successes. positive-paired.csv reports Positive minus Multi with paired Monte Carlo standard errors.
- positive-checks.csv evaluates the bounded selections for the four largest growth errors under either rule, counting each shared ID once. It reruns the winning start to recover the same conditional mode and checks the likelihood, gradient, curvature and standard errors independently in RTMB. The checks retain all extreme estimates.
- positive_example.R recreates the largest growth error in the bounded rule. positive-example.csv gives observed counts by size and the four age contributions to expected counts summed over all hauls. Generated uses the simulated log weights. Ordinary and Corrected use the conditional modes recovered from each passing fit. Plotting both methods leaves the original selection intact.

## Positive mortality with growth from 10 to 20

The `--bounded` run fits both the ordinary and ridge-corrected objectives with 10 ≤ g ≤ 20 and Z ≥ 1e−8. The same domain applies to the optimizer, Newton updates and numerical derivatives. A final estimate on a boundary is logged as a failed interior fit for the two-sided Hessian and interval checks. The 95% Wald intervals use each selected fit’s covariance on the original fitted scales.

- multistart_config.R uses the original ten vectors. Start 1 had g = 21. We project this one entry to 20 for the first ordinary start and the ridge fallback. All 49 other entries stay unchanged. bounded-starts.csv records the actual inputs. The 1.4 start_factor in the summary identifies the original study.
- bounded-attempts.csv records 10,000 ordinary fits and 1,000 separate corrected fits. On each dataset the smallest final NLL among passing ordinary fits wins, with exact ties going to the first start. Only when all ten fail can a passing ridge fit supply the result. bounded-fits.csv records every decision, including failures. bounded-path.csv gives results as each start is added.
- The `--control` run changes start 1 to 20 with positive mortality and leaves growth free during estimation. bounded-control-attempts.csv contains the two changed attempts per dataset. multistart_summary.R combines these with unchanged ordinary starts 2–10 from positive-attempts.csv and recomputes ranks from the exact hexadecimal NLLs. bounded-control-fits.csv records the resulting decisions.
- bounded-metrics.csv compares Bounded (both constraints), Positive (mortality only), Control (mortality only, adjusted first start), Multi (neither constraint), Retry, BestBounded (ordinary alone) and BoundedRidge (corrected alone). Accepted uses each method’s passing fits. Matched uses the shared successes of Bounded and Positive. SameStart uses the shared successes of Bounded and Control. bounded-paired.csv gives Bounded minus the specified reference and paired Monte Carlo standard errors. Convergence always uses all 1,000 datasets.
- bounded-checks.csv compares RTMB and Rust at the selected parameters and recovered conditional modes for the four largest growth errors from each of the two main runs where a bounded fit passed. Overlapping IDs appear once. All passing estimates remain in the performance measures.

## Ten ridge starts after ten ordinary starts

The final comparison keeps all ten ordinary fits from the bounded run. It uses the same bounded-starts.csv vectors for ten fresh ridge-corrected fits on each dataset. Both methods constrain growth to 10–20 and total mortality to at least 1e−8. The first growth start is 20 as in the previous comparison. To rerun this step after the bounded study, keep the same single-thread BLAS settings and run

```sh
Rscript --vanilla multistart.R --ridge10
Rscript --vanilla ridge10_summary.R --ridge10
Rscript --vanilla check_multistart.R --ridge10
```

- multistart.R verifies each simulated count hash and reproduces the original bounded ridge start 1 at full precision. ridge10-attempts.csv holds 10,000 corrected attempts. The 10,000 ordinary attempts are in bounded-attempts.csv. The two sets of ranks are independent. Only passing fits get a rank, based on final NLL with exact ties going to the earlier start.
- ridge10_summary.R retains the best passing ordinary fit wherever one exists. Only if all ordinary attempts fail does it choose the passing ridge fit with lowest corrected NLL. ridge10-fits.csv records one decision per dataset, including failures. The start column identifies the selected vector for either method. For corrected selections where ridge start 1 passed, ridge_nll_improvement gives its final NLL minus the winning corrected NLL. The winning fit supplies all estimates and standard errors.
- ridge10-path.csv holds the ordinary starts fixed at ten. The starts column counts the first k corrected vectors available for fallback. Changes along this path depend on the order of the vectors.
- ridge10-metrics.csv reports Bounded (one ridge fallback), Ridge10 (ten ridge starts), BestBounded (ordinary alone), BoundedRidge (ridge start 1 alone) and BestRidge (best of ten corrected starts alone). Accepted uses each strategy’s passing fits for estimation and all 1,000 for convergence. Matched compares both fallback rules on shared successes. Fallback isolates their shared ridge selections. Recovered contains newly successful datasets. RidgeMatched compares corrected-only strategies on shared successes. ridge10-paired.csv gives the ten-start result minus the corresponding single-ridge-start reference, with paired Monte Carlo standard errors.
- ridge10-checks.csv compares RTMB with Rust at the selected values and conditional modes for the four largest growth errors under each fallback rule, all newly successful datasets and dataset 427. Each ID appears once.

## One ordinary retry from the best of ten bounded ridge fits

The single-retry steps of run_simulations.sh use the full-precision bounded.rds and ridge10.rds files in build/ and the previous ridge10-fits.csv decisions. To rerun just these steps after the ten-start studies, use the same thread limits as run_simulations.sh.

```sh
Rscript --vanilla retry10.R --bounded
Rscript --vanilla retry10_summary.R
Rscript --vanilla check_retry10.R --bounded
```

- Keep the ordinary fit with the lowest final NLL among passing candidates from the ten starts, if any. When every ordinary attempt fails, rank passing ridge fits by corrected NLL with ties broken by start order. If every ridge fit also fails, retain the failure. Only a passing ridge fit can supply starting values.
- retry10.R verifies the count hashes and rank of each selected ridge fit. The main retry uses its five final parameters, fresh zero log weights, a new ordinary objective and the same growth and mortality limits. The separate haul sensitivity replays that winning ridge fit exactly and uses its 400 conditional log weights as well. Each retry solves the ordinary inner problem again. The logs retry10-attempts.csv and retry10-haul.csv contain one row per eligible dataset. The start_ fields are the five inputs, donor_start indexes bounded-starts.csv, and donor_nll_hex preserves the corrected objective.
- retry10-fits.csv records the main decision for every dataset. Ordinary and Corrected identify the original winners. Retry uses the ordinary retry and its own uncertainty if it passes. Failed means both sets of starts failed. The start field identifies the winning original start or the donor for a retry. Missing retry flags distinguish skipped cases from failed retries.
- retry10-metrics.csv compares direct fallback (Ridge10), the five-parameter retry (Retry10) and the separate sensitivity (Retry10Haul). Accepted uses all datasets for convergence and each rule’s passing fits for accuracy. Retried restricts both rules to the same cases that required a ridge fit. retry10-paired.csv gives changes from direct fallback and paired Monte Carlo standard errors for both samples.
- retry10-checks.csv compares the ordinary retry with RTMB at each endpoint where the optimizer returned code zero. Both engines use the same conditional modes. The gradient and Hessian checks still apply after a nominal optimizer success.

## Ordinary retries from every passing bounded ridge fit

After the single-retry comparison, run the final three commands of run_simulations.sh with the same thread limits.

```sh
Rscript --vanilla retry10.R --allretry
Rscript --vanilla retry10_summary.R --allretry
Rscript --vanilla check_retry10.R --allretry
```

- Keep the original ordinary winner whenever available. Otherwise, run one new ordinary fit from each passing ridge fit among the same ten starts. Retain all vectors, including near ties. Each attempt has a new ordinary objective, growth bounded to 10–20 and a positive mortality floor of 1e−8. The primary run starts the five parameters at their final full-precision ridge estimates and the haul log weights at zero. The separate haul run also initializes the 400 log weights from that ridge solution. Both re-estimate the weights.
- Among passing ordinary retries, take the lowest final ordinary NLL. Exact ties favor the earlier original start. If every retry fails, retain the passing ridge fit with the lowest corrected NLL. The two objectives are ranked separately. If all 20 initial fits fail, retain that failure and skip retries.
- allretry-attempts.csv and allretry-haul.csv log the primary and haul retries, respectively. Each row is identified by id and donor_start. donor_rank is the corrected NLL rank. nll_rank is the ordinary retry rank among passing retries for that dataset. The hexadecimal fields preserve both full-precision objectives. The primary rank-one donor attempts must reproduce the previous single-retry log exactly.
- allretry-fits.csv and allretry-haul-fits.csv give one decision per dataset, including retry_attempts and retry_passes. The start column is the selected original vector or, for a winning retry, its ridge donor. Only an accepted retry has donor_start and donor_rank in the decision log. All estimates, diagnostics and standard errors come from the selected fit.
- allretry-metrics.csv compares direct ridge fallback (Ridge10), one ordinary retry from the best ridge fit (Retry10), retries from every passing ridge fit (AllRetry) and the separate haul sensitivity (AllRetryHaul). Accepted uses all 1,000 datasets for convergence and passing fits for accuracy. Retried uses only datasets eligible for retries. allretry-paired.csv gives paired changes from Retry10 and their Monte Carlo standard errors. allretry-checks.csv compares each code-zero retry endpoint with RTMB, including standard errors for passing fits.
