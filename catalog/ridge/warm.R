# Check the warm starts and reconstruct coverage from the same count hashes.
refits <- read.csv("warm-fits.csv")
starts <- read.csv("warm-convergence.csv")
start_metrics <- read.csv("warm-metrics.csv")
start_labels <- c(Ordinary = "Original", Fixed = "Fixed only", Modes = "Fixed + haul",
                  Corrected = "Corrected fit", RetryFixed = "Retry fixed", RetryModes = "Retry both")
start_order <- names(start_labels)[1:4]
base_fit <- filter(main_trials, method == "Ordinary") |> arrange(id)
donor_fit <- filter(main_trials, method == "Corrected") |> arrange(id)
refit_fixed <- filter(refits, strategy == "Fixed") |> arrange(id)
refit_modes <- filter(refits, strategy == "Modes") |> arrange(id)
fixed_result <- filter(starts, strategy == "Fixed")
mode_result <- filter(starts, strategy == "Modes")
stopifnot(nrow(refits) == 2000L, nrow(starts) == 6, nrow(start_metrics) == 70,
          all(starts$attempts == 1000), all(starts$max_gradient < 1e-4),
          all(starts$max_inner < 1e-8), all(starts$min_eigen > 0), all(starts$max_asymmetry < 1e-3),
          all(refits$method == "Ordinary"), all(refits$source[refits$passed] == "Passed"),
          all(refit_fixed$mode_start_norm == 0), identical(refit_fixed$source, refit_modes$source),
          identical(base_fit$id, 1:1000), identical(base_fit$hash, donor_fit$hash))
for (x in list(refit_fixed, refit_modes)) {
  counts <- filter(starts, strategy == x$strategy[1])
  stopifnot(identical(x$id, base_fit$id), identical(x$hash, base_fit$hash),
            identical(x$source == "Passed", donor_fit$passed),
            sum(x$passed) == counts$accepted, sum(x$passed & base_fit$passed) == counts$retained,
            sum(x$passed & !base_fit$passed) == counts$gained,
            sum(!x$passed & base_fit$passed) == counts$lost)
  for (k in names(labels)) {
    use <- x$source != "Fallback"
    stopifnot(identical(x[[paste0("start_", k)]][use], donor_fit[[k]][use]))
  }
}
# Check each individual interval on the common subset, including disagreements.
coverage_changes <- function(x) {
  use <- base_fit$passed & x$passed
  vapply(names(labels), function(k) {
    target <- accepted$target[accepted$parameter == k][1]
    covers <- function(d) abs(d[[k]][use] - target) <= qnorm(0.975) * d[[paste0("se_", k)]][use]
    sum(covers(x) != covers(base_fit))
  }, integer(1))
}
stopifnot(all(coverage_changes(refit_fixed) == 0))
start_rows <- function(which_sample, keys = start_order) {
  start_metrics |> filter(sample == which_sample, strategy %in% keys) |>
    arrange(match(parameter, names(labels)), match(strategy, keys))
}
start_growth <- start_rows("Accepted", names(start_labels)) |> filter(parameter == "g")
matched_fixed <- start_rows("BothFixed") |> filter(parameter == "g")
matched_modes <- start_rows("BothModes") |> filter(parameter == "g")
shared_n <- unique(start_rows("AllFour")$n)
stopifnot(all(matched_fixed$n == fixed_result$retained), all(matched_modes$n == mode_result$retained),
          all(start_growth$n == starts$accepted[match(start_growth$strategy, starts$strategy)]),
          identical(start_growth$covered[c(1,4)], growth$covered),
          length(shared_n) == 1, shared_n == sum(base_fit$passed & refit_fixed$passed &
                                                   refit_modes$passed & donor_fit$passed))
start_table <- function(data, growth_only = FALSE) {
  rows <- data |>
    mutate(fit = unname(start_labels[strategy]), coverage = pcent(coverage),
           bias = sprintf("%+.5f", bias), rmse = sprintf("%.5f", rmse))
  if (growth_only) {
    tbl <- rows |> select(fit, n, bias, rmse, coverage) |> gt() |>
      cols_label(n = "Passed", fit = "Strategy") |>
      tab_style(style = cell_fill(color = "#e9f3f4"), locations = cells_body(rows = 2:3))
  } else {
    rows <- rows |> mutate(param = if_else(duplicated(parameter), "", unname(labels[parameter])))
    tbl <- rows |> select(param, fit, bias, rmse, coverage) |> gt() |>
      cols_label(param = "Parameter", fit = "Strategy") |>
      tab_style(style = cell_fill(color = "#e9f3f4"),
                locations = cells_body(rows = which(rows$parameter %in% names(labels)[c(1,3,5)])))
  }
  tbl |> cols_label(bias = "Bias", rmse = "RMSE", coverage = "Coverage") |>
    cols_align("right", columns = c(bias, rmse, coverage)) |> sim_style()
}
