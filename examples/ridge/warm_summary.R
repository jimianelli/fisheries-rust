# Rebuild the matched comparison from the public logs only.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("check_fits.R")
primary <- read.csv("results/sim-fits.csv") |> mutate(strategy = method)
refits <- read.csv("results/warm-fits.csv")
fits <- bind_rows(primary, refits)
stopifnot(nrow(fits) == 4000, all(primary$start_factor == 1.4),
          all(refits$method == "Ordinary"), all(table(fits$id, fits$strategy) == 1),
          n_distinct(fits$hash) == 1000, nrow(distinct(fits, id, hash, seed)) == 1000,
          all(fits$seed == fits$id + 260000L))
check_fits(fits)
get_rows <- function(key) filter(fits, strategy == key) |> arrange(id)
ordinary <- get_rows("Ordinary")
corrected <- get_rows("Corrected")
fixed <- get_rows("Fixed")
modes <- get_rows("Modes")
has_vector <- apply(is.finite(as.matrix(corrected[names(truth)])), 1, all)
for (x in list(fixed, modes)) {
  stopifnot(identical(x$id, 1:1000),
            identical(x$source == "Passed", corrected$passed),
            identical(x$source == "Fallback", !unname(has_vector)),
            all(is.finite(x$mode_start_norm)))
  for (k in names(truth)) {
    expected <- ifelse(has_vector, corrected[[k]], 1.4 * truth[[k]])
    stopifnot(max(abs(x[[paste0("start_", k)]] - expected)) < 1e-12)
  }
}
stopifnot(all(fixed$mode_start_norm == 0), all((modes$mode_start_norm > 0) == has_vector))

# A retry policy retains every original pass and uses the second result
# only after failure. It never selects a fit on the basis of its estimate.
retry <- function(second, key) {
  bind_rows(ordinary[ordinary$passed, ], second[!ordinary$passed, ]) |>
    arrange(id) |> mutate(strategy = key)
}
policies <- bind_rows(fits, retry(fixed, "RetryFixed"), retry(modes, "RetryModes")) |>
  mutate(original = ordinary$passed[id], change = as.integer(passed) - as.integer(original))
conv <- policies |>
  group_by(strategy) |>
  summarise(attempts = n(), accepted = sum(passed), convergence = accepted / attempts,
            retained = sum(original & passed), gained = sum(!original & passed),
            lost = sum(original & !passed), neither = sum(!original & !passed),
            delta = mean(change), delta_mcse = sd(change) / sqrt(attempts),
            code_zero = sum(code == 0, na.rm = TRUE), failed_code = sum(reason == "Optimizer code"),
            failed_gradient = sum(reason == "Gradient"), failed_error = sum(reason == "Numerical error"),
            max_gradient = max(gradient[passed]), max_inner = max(inner_gradient[passed]),
            min_eigen = min(min_eigen[passed]), max_asymmetry = max(asymmetry[passed]),
            .groups = "drop")
stopifnot(all(conv$attempts == 1000), all(conv$accepted == conv$retained + conv$gained),
          all(conv$retained + conv$lost == sum(ordinary$passed)),
          all(conv$accepted + conv$failed_code + conv$failed_gradient + conv$failed_error == 1000))
accepted <- filter(policies, passed)
pair <- function(other) {
  filter(accepted, strategy %in% c("Ordinary", other$strategy[1]),
         original, other$passed[id]) |> mutate(sample = paste0("Both", other$strategy[1]))
}
samples <- bind_rows(mutate(accepted, sample = "Accepted"), pair(fixed), pair(modes),
                     filter(accepted, strategy %in% unique(fits$strategy), original,
                            corrected$passed[id], fixed$passed[id], modes$passed[id]) |>
                       mutate(sample = "AllFour"))
metrics <- map_dfr(names(truth), function(k) {
  samples |>
    transmute(sample, strategy, parameter = k, target = truth[[k]],
              err = .data[[k]] - target, hit = abs(err) <= qnorm(0.975) * .data[[paste0("se_", k)]]) |>
    group_by(sample, strategy, parameter, target) |>
    summarise(n = n(), bias = mean(err), rmse = sqrt(mean(err^2)),
              covered = sum(hit), coverage = covered / n,
              bias_mcse = sd(err) / sqrt(n), rmse_mcse = sd(err^2) / (2 * rmse * sqrt(n)),
              .groups = "drop")
})
stopifnot(nrow(metrics) == 70, all(metrics$n > 1), all(is.finite(metrics$bias)),
          all(is.finite(metrics$rmse)), all(between(metrics$coverage, 0, 1)))
print(conv, width = Inf)
print(filter(metrics, parameter == "g"), width = Inf)
write.csv(conv, "results/warm-convergence.csv", row.names = FALSE)
write.csv(metrics, "results/warm-metrics.csv", row.names = FALSE)

# Reuse the full pairing and start checks above for the three-step strategies.
source("summary_helpers.R")
source("sequence_summary.R")
summarize_sequence(ordinary, corrected, fixed, modes)
