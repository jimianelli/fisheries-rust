# Compare direct fallback with a single ordinary retry from the winning ridge
# fit. The retry can change which fit we use, never whether a fit is available.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("summary_helpers.R")
source("check_fits.R")
prior <- read.csv("results/ridge10-fits.csv", colClasses = c(nll = "character"))
donors <- filter(prior, selected == "Corrected")
stopifnot(identical(prior$id, 1:1000), all(prior$method == "Ridge10"),
          all(prior$seed == 260000L + prior$id), n_distinct(prior$hash) == 1000L,
          identical(prior$selected == "Ordinary", prior$ordinary_passes > 0L),
          identical(prior$passed, prior$ordinary_passes + prior$ridge_passes > 0L))
read_retries <- function(tag) {
  x <- read.csv(paste0("results/retry10-", tag, ".csv"), colClasses = c(nll = "character"))
  check_fits(mutate(x, nll = as.numeric(nll)))
  stopifnot(identical(x$id, donors$id), identical(x$seed, donors$seed),
            identical(x$hash, donors$hash), identical(x$donor_start, donors$start),
            all(x$method == "Ordinary"), all(x$g > 10 & x$g < 20 & x$z > mortality_floor, na.rm = TRUE),
            all(abs(as.numeric(x$donor_nll_hex) - as.numeric(donors$nll)) < 1e-10))
  for (k in names(truth))
    stopifnot(all(abs(x[[paste0("start_", k)]] - donors[[k]]) < 1e-12))
  x
}
fixed <- read_retries("attempts")
haul <- read_retries("haul")
stopifnot(all(fixed$mode_start_norm == 0), all(haul$mode_start_norm > 0))

# Replace the whole fit, including all five standard errors, on retry success.
# 'start' names the original ten-start winner. On a retry it identifies the donor.
select_retry <- function(x, key) {
  replace <- filter(x, passed) |>
    select(id, code, nll, gradient, inner_gradient, min_eigen, asymmetry,
           all_of(names(truth)), starts_with("se_")) |>
    mutate(selected = "Retry")
  out <- prior |>
    select(-ridge_nll_improvement) |>
    left_join(select(x, id, donor_start, retry_reason = reason, retry_passed = passed), by = "id") |>
    mutate(method = key, retry_attempted = !is.na(donor_start)) |>
    rows_update(replace, by = "id")
  stopifnot(identical(out$passed, prior$passed), identical(out$selected == "Retry", out$id %in% replace$id),
            identical(out$retry_attempted, prior$selected == "Corrected"),
            identical(is.na(out$g), !out$passed))
  ok <- filter(out, passed)
  stopifnot(all(ok$code == 0), all(ok$gradient < 1e-4), all(ok$inner_gradient < 1e-8),
            all(ok$min_eigen > 0), all(ok$asymmetry < 1e-3), all(ok$z > mortality_floor),
            all(ok$g > 10 & ok$g < 20), all(is.finite(as.numeric(ok$nll))))
  print(count(out, selected, retry_reason))
  print(summarise(ok, max_gradient = max(gradient), max_inner = max(inner_gradient),
                  min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
  out
}
main <- select_retry(fixed, "Retry10")
sensitivity <- select_retry(haul, "Retry10Haul")
errors <- bind_rows(prior, main, sensitivity) |> mutate(start_factor = 1.4) |> fit_errors()
samples <- bind_rows(mutate(errors, sample = "Accepted"),
                     filter(errors, id %in% donors$id) |> mutate(sample = "Retried"))
metrics <- samples |> error_summary() |>
  mutate(attempts = if_else(sample == "Accepted", nrow(prior), NA_integer_),
         convergence = n / attempts, covering_per_attempt = covered / attempts)
paired <- map_dfr(unique(samples$sample), function(group) {
  map_dfr(c("Retry10", "Retry10Haul"), function(key) {
    matched <- filter(samples, sample == group, method %in% c("Ridge10", key))
    stopifnot(all(table(matched$id, matched$parameter, matched$method) == 1L))
    paired_changes(matched, "Ridge10", key) |>
      mutate(sample = group, reference = "Ridge10", method = key, .before = 1)
  })
})
stopifnot(all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)), all(between(metrics$coverage, 0, 1)),
          all(is.finite(as.matrix(select(paired, starts_with("delta_"))))))
print(filter(metrics, parameter %in% names(truth), sample == "Accepted") |>
        select(method, parameter, n, bias, rmse, covered, coverage), n = Inf)
print(filter(paired, method == "Retry10", sample == "Accepted"), width = Inf)
write.csv(main, "results/retry10-fits.csv", row.names = FALSE)
write.csv(metrics, "results/retry10-metrics.csv", row.names = FALSE)
write.csv(paired, "results/retry10-paired.csv", row.names = FALSE)
