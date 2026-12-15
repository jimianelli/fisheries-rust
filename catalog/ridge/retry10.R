# Verify the claim that both strategies give identical fits, including SEs.
rt10_log <- read.csv("retry10-fits.csv")
rt10_trials <- read.csv("retry10-attempts.csv", colClasses = c(donor_nll_hex = "character"))
rt10_haul <- read.csv("retry10-haul.csv", colClasses = c(donor_nll_hex = "character"))
rt10_checks <- read.csv("retry10-checks.csv")
rt10_metrics <- read.csv("retry10-metrics.csv") |> filter(parameter %in% names(labels))
rt10_delta <- read.csv("retry10-paired.csv")
rt10_ok <- filter(rt10_log, passed)
rt10_n <- nrow(rt10_trials)
rt10_pass <- sum(rt10_trials$passed)
rt10_code <- filter(rt10_trials, code == 0)
rt10_old <- filter(retry_fits, selected == "Retry")
stopifnot(identical(rt10_log$id, r10_log$id), identical(rt10_log$hash, r10_log$hash),
          identical(rt10_log$seed, r10_log$seed), identical(rt10_log$selected, r10_log$selected),
          identical(rt10_log$passed, r10_log$passed), identical(rt10_log$start, r10_log$start),
          identical(rt10_log$retry_attempted, r10_log$selected == "Corrected"),
          identical(rt10_log$retry_reason[rt10_log$retry_attempted], rt10_trials$reason),
          all(rt10_log$selected[rt10_old$id] == "Ordinary"), rt10_pass == 0L,
          all(rt10_trials$mode_start_norm == 0), all(rt10_haul$mode_start_norm > 0),
          identical(rt10_checks$id, rt10_code$id), all(rt10_checks$nll_gap < 1e-7),
          all(rt10_checks$gradient >= 1e-4), all(rt10_checks$rtmb_gradient >= 1e-4),
          all(rt10_checks$asymmetry >= 1e-3), all(rt10_checks$rtmb_asymmetry >= 1e-3),
          all(rt10_trials$reason %in% c("Gradient", "Optimizer code")),
          nrow(rt10_delta) == 28L, all(as.matrix(select(rt10_delta, starts_with("delta_"))) == 0))
for (k in c(names(labels), paste0("se_", names(labels)), "gradient", "inner_gradient",
            "min_eigen", "asymmetry", "code", "nll"))
  stopifnot(identical(rt10_log[[k]], r10_log[[k]]))
for (x in list(rt10_trials, rt10_haul)) {
  stopifnot(identical(x$id, r10_rc$id), identical(x$hash, r10_rc$hash),
            identical(x$donor_start, r10_rc$start), all(x$method == "Ordinary"), !any(x$passed),
            identical(x$donor_nll_hex, r10_best$nll_hex[x$id]))
  for (k in names(labels))
    stopifnot(all(abs(x[[paste0("start_", k)]] - r10_rc[[k]]) < 1e-12))
}
stopifnot(nrow(rt10_metrics) == 30L)
for (i in seq_len(nrow(rt10_metrics))) {
  row <- rt10_metrics[i, ]
  d <- if (row$sample == "Accepted") rt10_ok else filter(rt10_ok, retry_attempted)
  err <- d[[row$parameter]] - row$target
  hit <- r10_coverage(d, row$parameter, row$target)
  stopifnot(nrow(d) == row$n, sum(hit) == row$covered, abs(mean(hit) - row$coverage) < 1e-10,
            abs(mean(err) - row$bias) < 1e-10, abs(sqrt(mean(err^2)) - row$rmse) < 1e-10)
}
rt10_all <- filter(rt10_metrics, method == "Retry10", sample == "Accepted")
rt10_subset <- filter(rt10_metrics, method == "Retry10", sample == "Retried")
rt10_g <- filter(rt10_all, parameter == "g")
rt10_sub_g <- filter(rt10_subset, parameter == "g")
rt10_table <- function(x) {
  x |> arrange(match(parameter, names(labels))) |>
    transmute(parameter = unname(labels[parameter]), bias = sprintf("%+.4f", bias),
              rmse = fmt(rmse, 4), hits = paste0(covered, "/", n), coverage = pcent(coverage)) |>
    gt() |> cols_label(parameter = "Parameter", bias = "Bias", rmse = "RMSE",
                       hits = "Covered", coverage = "Coverage") |>
    cols_align("right", columns = -parameter) |>
    tab_style(style = cell_fill(color = "#e9f3f4"), locations = cells_body(rows = c(1, 3, 5))) |>
    sim_style()
}
