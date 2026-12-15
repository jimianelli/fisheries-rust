# Calculate all summaries from the two public fit logs, including failures.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("summary_helpers.R")
all_fits <- bind_rows(read.csv("results/sim-fits.csv"), read.csv("results/sim-start.csv"))
stopifnot(nrow(all_fits) == 4000, all(sort(unique(all_fits$id)) == 1:1000),
          identical(sort(unique(all_fits$start_factor)), c(1.1, 1.4)),
          all(all_fits$seed == all_fits$id + 260000),
          all(table(all_fits$id, all_fits$method, all_fits$start_factor) == 1),
          n_distinct(all_fits$hash) == 1000,
          nrow(distinct(all_fits, id, hash, fish, occupied)) == 1000)
source("check_fits.R")
check_fits(all_fits)
all_fits <- all_fits |>
  group_by(start_factor, id) |> mutate(both = all(passed)) |> ungroup()

convergence <- all_fits |>
  group_by(start_factor, method) |>
  summarise(attempts = n(), code_zero = sum(code == 0, na.rm = TRUE),
            failed_code = sum(reason == "Optimizer code"),
            failed_error = sum(reason == "Numerical error"),
            failed_gradient = sum(reason == "Gradient"),
            failed_other = sum(reason %in% c("Objective or inner mode", "Hessian or SE")),
            accepted = sum(passed), both_passed = sum(both),
            accepted_with_warning = sum(passed & warnings > 0),
            max_gradient = max(gradient[passed]), max_inner = max(inner_gradient[passed]),
            min_eigen = min(min_eigen[passed]), max_asymmetry = max(asymmetry[passed]),
            convergence = accepted / attempts,
            lower = wilson(convergence, attempts, -1), upper = wilson(convergence, attempts, 1),
            .groups = "drop")
stopifnot(with(convergence, all(attempts == accepted + failed_gradient + failed_other +
                                                  failed_error + failed_code)))
long <- fit_errors(all_fits)
samples <- bind_rows(mutate(long, sample = "Accepted"),
                     filter(long, both) |> mutate(sample = "Both"))
metrics <- error_summary(samples) |>
  left_join(select(convergence, start_factor, method, attempts), by = c("start_factor", "method")) |>
  mutate(covering_per_attempt = if_else(sample == "Accepted", covered / attempts, NA_real_))
delta <- paired_changes(filter(long, both), "Ordinary", "Corrected")
stopifnot(nrow(convergence) == 4, nrow(metrics) == 56, nrow(delta) == 14,
          all(metrics$n > 1), all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)),
          all(metrics$coverage >= 0 & metrics$coverage <= 1))
print(convergence, width = Inf)
print(metrics |> filter(parameter %in% names(truth)) |>
        select(start_factor, sample, method, parameter, n, bias, rmse, covered, coverage),
      n = Inf, width = Inf)
print(delta, n = Inf, width = Inf)
write.csv(metrics, "results/sim-metrics.csv", row.names = FALSE)
write.csv(convergence, "results/sim-convergence.csv", row.names = FALSE)
write.csv(delta, "results/sim-paired.csv", row.names = FALSE)

# Use the same estimates, standard errors and paired calculations for the selection rule.
source("fallback_summary.R")
summarize_fallback(filter(all_fits, start_factor == 1.4), filter(long, start_factor == 1.4))
