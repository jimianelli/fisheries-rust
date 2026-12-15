# Rebuild selection and performance from public logs. The full-precision
# ranks in the attempt log apply only to passing ordinary fits.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("check_fits.R")
source("summary_helpers.R")
attempts <- read.csv("results/multistart-attempts.csv", colClasses = c(nll_hex = "character")) |>
  mutate(nll = as.numeric(nll_hex)) |> arrange(id, start)
baseline <- read.csv("results/sim-fits.csv", colClasses = c(nll = "character")) |>
  mutate(nll_text = nll, nll = as.numeric(nll))
ordinary <- filter(baseline, method == "Ordinary") |> arrange(id)
corrected <- filter(baseline, method == "Corrected") |> arrange(id)
retry <- read.csv("results/sequence-fits.csv") |> filter(method == "Retry") |> arrange(id)
stopifnot(nrow(attempts) == 10000, all(attempts$method == "Ordinary"),
          identical(attempts$id, rep(1:1000, each = 10)),
          identical(attempts$start, rep(1:10, 1000)),
          n_distinct(attempts$hash) == 1000, all(attempts$seed == 260000L + attempts$id),
          all(attempts$passed == !is.na(attempts$nll_rank)))
for (x in list(ordinary, corrected, retry)) {
  stopifnot(identical(x$id, 1:1000), all(x$start_factor == 1.4),
            identical(x$hash[attempts$id], attempts$hash),
            identical(x$seed[attempts$id], attempts$seed))
}
check_fits(baseline)
check_fits(attempts)
valid <- filter(attempts, passed)
stopifnot(all(is.finite(valid$nll)))
rank_check <- valid |> arrange(id, nll_rank) |> group_by(id) |>
  summarise(complete = all(nll_rank == seq_len(n())), ordered = identical(order(nll, start), seq_len(n())),
            .groups = "drop")
stopifnot(all(rank_check$complete), all(rank_check$ordered))

fields <- c("code", "nll", "gradient", "inner_gradient", "min_eigen", "asymmetry",
            names(truth), paste0("se_", names(truth)))
# The corrected NLL never enters the comparison. Join a corrected row only
# for a dataset lacking a passing ordinary fit.
choose <- function(k, first = FALSE) {
  eligible <- filter(valid, start <= k)
  picks <- eligible |> group_by(id) |>
    slice_min(if (first) start else nll_rank, n = 1, with_ties = FALSE) |> ungroup()
  fallback <- corrected |> filter(passed, !id %in% picks$id)
  selected <- bind_rows(select(picks, id, start, method, all_of(fields)),
                        select(fallback, id, method, all_of(fields)))
  corrected |>
    select(id, seed, hash, corrected_reason = reason) |>
    left_join(count(eligible, id, name = "ordinary_passes"), by = "id") |>
    left_join(selected, by = "id") |>
    mutate(ordinary_passes = coalesce(ordinary_passes, 0L),
           selected = coalesce(method, "Failed"), passed = selected != "Failed",
           method = if (first) "First" else "Multi")
}
runs <- map(1:10, choose)
best <- runs[[10]]
first <- choose(10, first = TRUE)
chosen <- filter(best, passed)
stopifnot(identical(runs[[1]]$passed, ordinary$passed | corrected$passed),
          identical(best$passed, first$passed), all(best$passed[retry$passed]),
          all((best$ordinary_passes > 0) == (best$selected == "Ordinary")),
          all(best$passed == (best$ordinary_passes > 0 | corrected$passed)),
          all(is.na(best$g) == !best$passed),
          all(chosen$code == 0), all(chosen$gradient < 1e-4), all(chosen$inner_gradient < 1e-8),
          all(chosen$min_eigen > 0), all(chosen$asymmetry < 1e-3))
# A positive improvement means that stopping at the first pass missed a
# lower ordinary NLL. The tolerance is diagnostic only, never used to rank.
best <- best |>
  mutate(first_start = first$start, nll_improvement = if_else(
    selected == "Ordinary", first$nll - nll, NA_real_))
stopifnot(all(best$nll_improvement[best$ordinary_passes > 0] >= 0))
path <- imap_dfr(runs, function(d, k) {
  ok <- filter(d, passed)
  err <- ok$g - truth[["g"]]
  data.frame(starts = k, ordinary = sum(d$selected == "Ordinary"),
             corrected = sum(d$selected == "Corrected"), failed = sum(!d$passed),
             accepted = nrow(ok), convergence = mean(d$passed), bias = mean(err),
             rmse = sqrt(mean(err^2)), covered = sum(abs(err) <= z95 * ok$se_g),
             coverage = mean(abs(err) <= z95 * ok$se_g))
})
stopifnot(identical(path$starts, 1:10), all(diff(path$ordinary) >= 0),
          all(diff(path$failed) <= 0), all(path$accepted + path$failed == 1000L))
# start_factor tags the original study (and the corrected fallback start).
# The winning ordinary start is recorded separately in multistart-fits.csv.
strategies <- bind_rows(ordinary, corrected, mutate(runs[[1]], method = "Fallback"), retry,
                        first, mutate(best, method = "BestOrdinary", passed = selected == "Ordinary"),
                        best) |> mutate(start_factor = 1.4)
errors <- fit_errors(strategies)
shared <- filter(errors, method %in% c("Retry", "Multi"), retry$passed[id])
stopifnot(all(table(shared$id, shared$method, shared$parameter) == 1L))
metrics <- bind_rows(mutate(errors, sample = "Accepted"), mutate(shared, sample = "Matched")) |>
  error_summary() |>
  mutate(attempts = if_else(sample == "Accepted", 1000L, NA_integer_),
         convergence = n / attempts, covering_per_attempt = covered / attempts)
paired <- bind_rows(
  paired_changes(shared, "Retry", "Multi") |> mutate(reference = "Retry"),
  paired_changes(filter(errors, method %in% c("First", "Multi")), "First", "Multi") |>
    mutate(reference = "First"))
stopifnot(all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)),
          all(between(metrics$coverage, 0, 1)),
          all(is.finite(as.matrix(select(paired, starts_with("delta_"))))))
print(path)
print(count(best, selected, ordinary_passes))
print(summarise(chosen, max_gradient = max(gradient), max_inner = max(inner_gradient),
                min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
print(filter(metrics, parameter %in% names(truth)) |>
        select(sample, method, parameter, n, bias, rmse, covered, coverage), n = Inf)
print(filter(paired, parameter == "g"), width = Inf)
print(filter(best, id %in% c(132,434,894)) |> select(id, selected, start, g, z, gradient, min_eigen))
print(summary(best$nll_improvement))
write.csv(mutate(best, nll = case_when(selected == "Corrected" ~ corrected$nll_text,
                                       selected == "Ordinary" ~ sprintf("%.17g", nll))),
          "results/multistart-fits.csv", row.names = FALSE)
write.csv(path, "results/multistart-path.csv", row.names = FALSE)
write.csv(metrics, "results/multistart-metrics.csv", row.names = FALSE)
write.csv(paired, "results/multistart-paired.csv", row.names = FALSE)
