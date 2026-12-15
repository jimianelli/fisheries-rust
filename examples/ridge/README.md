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

The timing comparison covers this specialized implementation on one simulated data set. The correction changes the approximation. Simulation across datasets would be needed to evaluate bias and interval coverage.
