# Hold all ten ordinary starts fixed and vary only how many ridge starts
# are available after ordinary failure. Rebuild the decisions from public logs.
options(warn = 2)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(purrr)})
source("simulation_fit.R")
source("check_fits.R")
source("summary_helpers.R")
source("multistart_config.R")
stopifnot(ridge10)
old <- read_attempts("results/bounded-attempts.csv")
prior <- read.csv("results/bounded-fits.csv") |> arrange(id)
ordinary <- filter(old, method == "Ordinary")
ridge <- read_attempts(result("attempts"))
single <- filter(ridge, start == 1)
stopifnot(identical(prior$id, 1:1000), all(prior$method == "Bounded"),
          all(prior$seed == 260000L + prior$id), n_distinct(prior$hash) == 1000L,
          all(ridge$method == "Corrected"),
          identical(single$nll_hex, filter(old, method == "Corrected")$nll_hex),
          identical(single$passed, filter(old, method == "Corrected")$passed))
for (x in list(ordinary, ridge)) {
  check_fits(x)
  stopifnot(identical(x$id, rep(1:1000, each = 10)), identical(x$start, rep(1:10, 1000)),
            identical(x$hash, prior$hash[x$id]), identical(x$seed, prior$seed[x$id]),
            all(x$z[x$passed] > min_z), all(x$z >= min_z, na.rm = TRUE),
            all(x$g[x$passed] > g_bounds[1] & x$g[x$passed] < g_bounds[2]),
            all(between(x$g, g_bounds[1], g_bounds[2]), na.rm = TRUE))
}
ord <- passing_starts(ordinary)
rc <- passing_starts(ridge)
best_ord <- filter(ord, nll_rank == 1L)
best_rc <- filter(rc, nll_rank == 1L)
fields <- c("id", "method", "start", "code", "nll", "gradient", "inner_gradient",
            "min_eigen", "asymmetry", names(truth), paste0("se_", names(truth)))
select_rule <- function(k) {
  available <- filter(rc, start <= k)
  # Rank within the corrected model only. Restrict fallback to IDs for
  # which no ordinary fit passed, regardless of either objective value.
  fallback <- available |> filter(!id %in% best_ord$id) |>
    arrange(id, nll_rank) |> distinct(id, .keep_all = TRUE)
  chosen <- bind_rows(select(best_ord, all_of(fields)), select(fallback, all_of(fields)))
  prior |>
    select(id, seed, hash, ordinary_passes, ridge1_reason = corrected_reason) |>
    left_join(count(available, id, name = "ridge_passes"), by = "id") |>
    left_join(chosen, by = "id") |>
    mutate(ridge_passes = coalesce(ridge_passes, 0L),
           selected = coalesce(method, "Failed"), passed = selected != "Failed",
           method = "Ridge10",
           ridge_nll_improvement = if_else(selected == "Corrected" & single$passed,
                                           single$nll - nll, NA_real_))
}
runs <- map(1:10, select_rule)
best <- runs[[10]]
path <- start_path(runs)
ok <- filter(best, passed)
rescued <- filter(best, passed, !prior$passed)
stopifnot(identical(runs[[1]]$selected, prior$selected),
          identical(prior$ordinary_passes, tabulate(ord$id, 1000)),
          identical(best$selected == "Ordinary", prior$selected == "Ordinary"),
          identical(filter(best, selected == "Ordinary")$start, best_ord$start),
          all(best$passed == (best$ordinary_passes > 0 | best$ridge_passes > 0)),
          all(best$passed[prior$passed]), all(rescued$selected == "Corrected"),
          all(best$ridge_nll_improvement >= 0, na.rm = TRUE), all(is.na(best$g) == !best$passed),
          all(path$ordinary == nrow(best_ord)), all(diff(path$failed) <= 0),
          all(path$accepted + path$failed == 1000L), all(ok$gradient < 1e-4),
          all(ok$inner_gradient < 1e-8), all(ok$min_eigen > 0), all(ok$asymmetry < 1e-3))
for (k in setdiff(fields, c("method", "start", "nll"))) {
  stopifnot(identical(runs[[1]][[k]], prior[[k]]))
}
strategies <- bind_rows(prior, best, mutate(best_ord, method = "BestBounded"),
                        mutate(single, method = "BoundedRidge"), mutate(best_rc, method = "BestRidge")) |>
  mutate(start_factor = 1.4)
errors <- fit_errors(strategies)
shared <- filter(errors, method %in% c("Bounded", "Ridge10"), prior$passed[id])
ridge_shared <- filter(errors, method %in% c("BoundedRidge", "BestRidge"), single$passed[id])
fallback <- filter(shared, prior$selected[id] == "Corrected")
for (d in list(shared, ridge_shared, fallback))
  stopifnot(all(table(d$id, d$method, d$parameter) == 1L))
metrics <- bind_rows(mutate(errors, sample = "Accepted"), mutate(shared, sample = "Matched"),
                     mutate(fallback, sample = "Fallback"), mutate(ridge_shared, sample = "RidgeMatched"),
                     filter(errors, method == "Ridge10", id %in% rescued$id) |> mutate(sample = "Recovered")) |>
  error_summary() |>
  mutate(attempts = if_else(sample == "Accepted", 1000L, NA_integer_),
         convergence = n / attempts, covering_per_attempt = covered / attempts)
paired <- bind_rows(
  paired_changes(shared, "Bounded", "Ridge10") |> mutate(reference = "Bounded", sample = "Matched"),
  paired_changes(fallback, "Bounded", "Ridge10") |> mutate(reference = "Bounded", sample = "Fallback"),
  paired_changes(ridge_shared, "BoundedRidge", "BestRidge") |>
    mutate(reference = "BoundedRidge", sample = "RidgeMatched"))
stopifnot(all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)), all(between(metrics$coverage, 0, 1)),
          all(is.finite(as.matrix(select(paired, starts_with("delta_"))))))
print(path)
print(table(old = prior$selected, new = best$selected))
print(count(best, selected, ridge_passes))
print(summarise(ok, max_gradient = max(gradient), max_inner = max(inner_gradient),
                min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
print(select(rescued, id, start, g, z, ridge_passes))
print(filter(metrics, parameter %in% c("g", "z")) |>
        select(sample, method, parameter, n, bias, rmse, covered, coverage), n = Inf)
print(filter(paired, parameter == "g"), width = Inf)
print(summary(best$ridge_nll_improvement))
write.csv(mutate(best, nll = if_else(passed, sprintf("%.17g", nll), NA_character_)),
          result("fits"), row.names = FALSE)
write.csv(path, result("path"), row.names = FALSE)
write.csv(metrics, result("metrics"), row.names = FALSE)
write.csv(paired, result("paired"), row.names = FALSE)
