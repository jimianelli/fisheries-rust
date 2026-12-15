# Calculate all summaries from the two public fit logs, including failures.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
z95 <- qnorm(0.975)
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

# Wilson limits reflect Monte Carlo uncertainty of each observed proportion.
wilson <- function(p, n, sign) {
  (p + z95^2/(2*n) + sign*z95*sqrt(p*(1-p)/n + z95^2/(4*n^2))) / (1 + z95^2/n)
}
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
# Bias and RMSE are on the five fitted scales. Also report the two SDs in
# original units with monotone back-transformed intervals.
long <- map_dfr(names(truth), function(k) {
  all_fits |>
    filter(passed) |>
    transmute(start_factor, method, id, both, parameter = k, target = truth[[k]],
              estimate = .data[[k]], se = .data[[paste0("se_", k)]],
              covered = abs(estimate - target) <= z95 * se)
})
long <- bind_rows(long, long |>
    filter(parameter %in% c("logsdrate", "logsdw")) |>
    mutate(parameter = sub("^log", "", parameter),
           estimate = exp(estimate), target = exp(target), se = NA_real_)) |>
  mutate(err = estimate - target, sq = err^2)
samples <- bind_rows(mutate(long, sample = "Accepted"),
                     filter(long, both) |> mutate(sample = "Both"))
error_summary <- function(samples) samples |>
  group_by(start_factor, sample, method, parameter, target) |>
  summarise(n = n(), mean_estimate = mean(estimate), bias = mean(err), rmse = sqrt(mean(sq)),
            bias_mcse = sd(err) / sqrt(n), rmse_mcse = sd(sq) / (2 * rmse * sqrt(n)),
            median_error = median(err), median_abs_error = median(abs(err)),
            covered = sum(covered), coverage = covered/n,
            coverage_lo = wilson(coverage, n, -1), coverage_hi = wilson(coverage, n, 1),
            .groups = "drop")
metrics <- error_summary(samples) |>
  left_join(select(convergence, start_factor, method, attempts), by = c("start_factor", "method")) |>
  mutate(covering_per_attempt = if_else(sample == "Accepted", covered / attempts, NA_real_))
# Monte Carlo SEs of paired changes use the within-pair covariance.
paired_changes <- function(pairs, reference, alternative) pairs |>
  transmute(start_factor, id, parameter, err, sq, covered,
            method = case_when(method == reference ~ "ref", method == alternative ~ "alt")) |>
  pivot_wider(names_from = method, values_from = c(err, sq, covered)) |>
  group_by(start_factor, parameter) |>
  summarise(n = n(), delta_bias = mean(err_alt - err_ref),
            delta_bias_mcse = sd(err_alt - err_ref) / sqrt(n),
            delta_rmse = sqrt(mean(sq_alt)) - sqrt(mean(sq_ref)),
            delta_rmse_mcse = sd(sq_alt / (2*sqrt(mean(sq_alt))) -
                                 sq_ref / (2*sqrt(mean(sq_ref)))) / sqrt(n),
            delta_coverage = mean(covered_alt - covered_ref),
            delta_coverage_mcse = sd(covered_alt - covered_ref) / sqrt(n),
            .groups = "drop")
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
