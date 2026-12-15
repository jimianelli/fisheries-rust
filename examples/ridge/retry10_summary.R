# Ordinary retries can replace a ridge fit but require a passing ridge fit
# to start. Both fallback rules therefore cover the same datasets.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("summary_helpers.R")
source("check_fits.R")
source("multistart_config.R")
tag <- if (allretry) "allretry" else "retry10"
method <- if (allretry) "AllRetry" else "Retry10"
reference <- if (allretry) "Retry10" else "Ridge10"
file_for <- function(part) paste0("results/", tag, "-", part, ".csv")
prior <- read.csv("results/ridge10-fits.csv", colClasses = c(nll = "character"))
donors <- filter(prior, selected == "Corrected")
stopifnot(identical(prior$id, 1:1000), all(prior$method == "Ridge10"),
          all(prior$seed == 260000L + prior$id), n_distinct(prior$hash) == 1000L,
          identical(prior$selected == "Ordinary", prior$ordinary_passes > 0L),
          identical(prior$passed, prior$ordinary_passes + prior$ridge_passes > 0L))
if (allretry) {
  # Verify the exact corrected NLL order before identifying every usable donor.
  ridge <- read_attempts("results/ridge10-attempts.csv") |> passing_starts() |>
    filter(id %in% donors$id) |> arrange(id, start)
  stopifnot(identical(ridge$hash, prior$hash[ridge$id]),
            identical(tabulate(ridge$id, 1000), ifelse(prior$ordinary_passes == 0, prior$ridge_passes, 0L)),
            identical(filter(ridge, nll_rank == 1)$start, donors$start))
}
read_retries <- function(part) {
  source <- if (allretry) ridge else donors
  x <- read.csv(file_for(part), colClasses = c(nll = "character", donor_nll_hex = "character"))
  check_fits(mutate(x, nll = as.numeric(nll)))
  stopifnot(identical(x$id, source$id), identical(x$seed, source$seed),
            identical(x$hash, source$hash), identical(x$donor_start, source$start),
            all(x$method == "Ordinary"), all(x$g > 10 & x$g < 20 & x$z > mortality_floor, na.rm = TRUE),
            all(abs(as.numeric(x$donor_nll_hex) - as.numeric(source$nll)) < 1e-10))
  for (k in names(truth))
    stopifnot(all(abs(x[[paste0("start_", k)]] - source[[k]]) < 1e-12))
  if (allretry) {
    stopifnot(identical(x$donor_rank, ridge$nll_rank), identical(x$donor_nll_hex, ridge$nll_hex))
    # Reconstruct the order from the ordinary objectives alone. For exact
    # ties, use the original vector index, irrespective of corrected rank.
    passing_starts(mutate(x, start = donor_start, nll = as.numeric(nll_hex)))
  }
  x
}
fixed <- read_retries("attempts")
haul <- read_retries("haul")
stopifnot(all(fixed$mode_start_norm == 0), all(haul$mode_start_norm > 0))

# Replace the whole fit, including all five standard errors, on retry success.
# 'start' names the original ten-start winner. On a retry it identifies the donor.
select_retry <- function(x, key) {
  if (allretry) {
    counts <- summarise(x, retry_attempts = n(), retry_passes = sum(passed), .by = id)
    x <- filter(x, nll_rank == 1L)
    stopifnot(!anyDuplicated(x$id), setequal(x$id, counts$id[counts$retry_passes > 0]))
  }
  replace <- filter(x, passed) |>
    select(id, code, nll, gradient, inner_gradient, min_eigen, asymmetry,
           all_of(names(truth)), starts_with("se_")) |>
    mutate(selected = "Retry")
  out <- select(prior, -ridge_nll_improvement)
  if (allretry) {
    out <- out |>
      left_join(counts, by = "id") |>
      mutate(across(c(retry_attempts, retry_passes), ~ coalesce(.x, 0L)),
             retry_attempted = retry_attempts > 0L) |>
      left_join(select(x, id, donor_start, donor_rank), by = "id") |>
      mutate(start = coalesce(donor_start, start))
  } else {
    out <- out |>
      left_join(select(x, id, donor_start, retry_reason = reason, retry_passed = passed), by = "id") |>
      mutate(retry_attempted = !is.na(donor_start))
  }
  out <- out |> mutate(method = key) |> rows_update(replace, by = "id")
  stopifnot(identical(out$passed, prior$passed), identical(out$selected == "Retry", out$id %in% replace$id),
            identical(out$retry_attempted, prior$selected == "Corrected"),
            identical(is.na(out$g), !out$passed))
  ok <- filter(out, passed)
  stopifnot(all(ok$code == 0), all(ok$gradient < 1e-4), all(ok$inner_gradient < 1e-8),
            all(ok$min_eigen > 0), all(ok$asymmetry < 1e-3), all(ok$z > mortality_floor),
            all(ok$g > 10 & ok$g < 20), all(is.finite(as.numeric(ok$nll))))
  print(if (allretry) count(out, selected, retry_passes) else count(out, selected, retry_reason))
  print(summarise(ok, max_gradient = max(gradient), max_inner = max(inner_gradient),
                  min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
  out
}
main <- select_retry(fixed, method)
sensitivity <- select_retry(haul, paste0(method, "Haul"))
single <- if (allretry) read.csv("results/retry10-fits.csv", colClasses = c(nll = "character"))
if (allretry) stopifnot(identical(single$id, prior$id), identical(single$hash, prior$hash),
                       identical(single$passed, prior$passed))
errors <- bind_rows(prior, single, main, sensitivity) |> mutate(start_factor = 1.4) |> fit_errors()
samples <- bind_rows(mutate(errors, sample = "Accepted"),
                     filter(errors, id %in% donors$id) |> mutate(sample = "Retried"))
metrics <- samples |> error_summary() |>
  mutate(attempts = if_else(sample == "Accepted", nrow(prior), NA_integer_),
         convergence = n / attempts, covering_per_attempt = covered / attempts)
paired <- map_dfr(unique(samples$sample), function(group) {
  map_dfr(c(method, paste0(method, "Haul")), function(key) {
    matched <- filter(samples, sample == group, method %in% c(reference, key))
    stopifnot(all(table(matched$id, matched$parameter, matched$method) == 1L))
    paired_changes(matched, reference, key) |>
      mutate(sample = group, reference = reference, method = key, .before = 1)
  })
})
stopifnot(all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)), all(between(metrics$coverage, 0, 1)),
          all(is.finite(as.matrix(select(paired, starts_with("delta_"))))))
print(filter(metrics, parameter %in% names(truth), sample == "Accepted") |>
        select(method, parameter, n, bias, rmse, covered, coverage), n = Inf)
print(filter(paired, method == .env$method, sample == "Accepted"), width = Inf)
write.csv(main, file_for("fits"), row.names = FALSE)
if (allretry) write.csv(sensitivity, file_for("haul-fits"), row.names = FALSE)
write.csv(metrics, file_for("metrics"), row.names = FALSE)
write.csv(paired, file_for("paired"), row.names = FALSE)
