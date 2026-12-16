# Five historical selectivity periods

This comparison uses the 1964–2024 pollock bridge with fishery selectivity breaks in 1980, 1991, 2000 and 2011. Both methods optimize the same Rust marginal negative log likelihood for 427 fixed parameters and 120 integrated random contrasts. The initial vector, random-effect indices, annual outputs and reference fit come from the bridge runner and archived results. The model estimates both log variances. The final point is interior.

## Reproduce

Provide the original `rtmb-engine-probe` directory with its adjacent `laplace-prototype` source, `pm-example` inputs, and `results/pm-blocks.rds`. The second argument of `verify.R` points to the local copy of the published `pollock-bridge` directory with its JSON and CSV files. In this directory, with `admbfmm` on the R library path, run

```sh
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
Rscript --vanilla blocks.R /path/to/rtmb-engine-probe 4
Rscript --vanilla verify.R /path/to/rtmb-engine-probe /path/to/fisheries-rust/pollock-bridge
```

Use one pair for an exploratory run. Its results stay in `.tmp`. Four measured pairs balance which optimizer goes first. A fresh RTMB tape and Rust evaluator are constructed for each fit. The Rust bridge compiles once before timing, with warnings treated as errors. The run requests eight workers for direct AD marginal Hessians. The backend chose six for this model.

## Read the results

- `timing.csv` has one row per fit. All times are elapsed seconds. `solver` includes the callbacks in scaled coordinates. `scale` builds the common initial metric, and `raw_check` reevaluates the stop in the model’s original coordinates. `polish` measures Newton refinement including its own AD marginal Hessian. `optimize` includes all these steps and mode retrieval. `total` also includes capture, import and validation, a fresh final marginal Hessian, curvature checks, estimates and standard errors. Compilation, CSV output and separate reference verification are outside that clock. `fn` and `gr` count observed solver calls. `reported_fn` and `reported_gr` come from the optimizer.
- `comparison.csv` compares each refined fit against the bridge’s archived Rust fit. The last two columns refer to the raw optimizer stop. `derived.csv` lists estimates and standard errors for the terminal year alongside the archive.
- `verification.csv` compares each first-pair stop with a freshly recorded, independent RTMB evaluator. The extra check tightens the inner tolerance to 1e-11. It also compares annual estimates and standard errors to the site CSV. `medians.csv` summarizes the four pairs.

The starting metric follows the bridge’s variance-model optimizer. It uses a Schur complement for the fixed effects and expected information of 30 per log variance. The initial Schur complement was indefinite. The bridge eigenvalue adjustment replaces each eigenvalue by the larger of its absolute value and 0.1 for this initial metric only. With the adjusted matrix factored as R′R, both solvers start at z = 0 and evaluate θ = θ₀ + R⁻¹z. FMM uses a scaled gradient threshold of 1e-4. The nlminb relative tolerance is 1e-10. Each search allows 1,000 iterations and sets eval.max to 1,001. The unscaled gradient test uses the original fixed coordinates. Whenever the maximum absolute gradient is at least 1e-6, both solvers receive the same direct marginal Newton procedure, and results retain the original return status.

[page-sha256.txt](page-sha256.txt) pins the published five-period numerical reference to its 16 December 2026 snapshot. All three locally copied files matched the live website byte for byte at the time of this comparison. The verification script checks the hashes before it compares values. Workload from other jobs was present during measurement. Use the individual pairs to judge elapsed-time variability.
