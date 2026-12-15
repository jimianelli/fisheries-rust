# Verify the selected estimates and intervals against all original and retry fits.
sequence_log <- read.csv("sequence-fits.csv")
sequence_stats <- read.csv("sequence-metrics.csv") |> filter(parameter %in% names(labels))
sequence_diff <- read.csv("sequence-paired.csv") |> filter(parameter %in% names(labels))
retry_fits <- filter(sequence_log, method == "Retry") |> arrange(id)
haul_fits <- filter(sequence_log, method == "RetryHaul") |> arrange(id)
sequence_rows <- function(group, keys) {
  sequence_stats |> filter(sample == group, method %in% keys) |>
    arrange(match(parameter, names(labels)), match(method, keys)) |>
    mutate(method = if_else(method == "RetryHaul", "Retry + haul", method))
}
retry_all <- sequence_rows("Accepted", c("Fallback", "Retry"))
retry_changed <- sequence_rows("ChangedRetry", c("Fallback", "Retry"))
retry_haul <- sequence_rows("Accepted", c("Retry", "RetryHaul"))
retry_growth <- filter(retry_all, parameter == "g")
changed_growth <- filter(retry_changed, parameter == "g")
retry_delta <- filter(sequence_diff, method == "Retry")
retry_gain <- filter(retry_delta, parameter == "g")
n_replaced <- sum(retry_fits$selected == "Retry")
n_haul <- sum(haul_fits$selected == "Retry")
stopifnot(nrow(sequence_log) == 2000, nrow(sequence_stats) == 45,
          nrow(sequence_diff) == 10, all(sequence_diff$n == hybrid$n),
          all(retry_changed$n == n_replaced), all(retry_all$n == hybrid$n),
          all(retry_fits$selected[extreme$id] == "Corrected"))
for (key in c("Retry", "RetryHaul")) {
  result <- if (key == "Retry") retry_fits else haul_fits
  second <- if (key == "Retry") refit_fixed else refit_modes
  replace_fit <- !base_fit$passed & second$source != "Fallback" & second$passed
  expected_stage <- ifelse(replace_fit, "Retry", ifelse(choices$passed, choices$selected, "Failed"))
  stopifnot(identical(result$id, choices$id), identical(result$hash, choices$hash),
            identical(result$seed, choices$seed), identical(result$selected, expected_stage),
            identical(result$passed, choices$passed),
            all(result$retry_start[replace_fit] == "Passed"))
  for (field in c(names(labels), paste0("se_", names(labels)), "code", "gradient",
                  "inner_gradient", "asymmetry", "min_eigen")) {
    expected_value <- ifelse(replace_fit, second[[field]], choices[[field]])
    stopifnot(identical(result[[field]], expected_value))
  }
  for (k in names(labels)) {
    row <- filter(sequence_stats, method == key, sample == "Accepted", parameter == k)
    diff_row <- filter(sequence_diff, method == key, parameter == k)
    use <- result$passed
    err <- result[[k]][use] - row$target
    old <- choices[[k]][use] - row$target
    covered <- abs(err) <= qnorm(.975) * result[[paste0("se_", k)]][use]
    delta_hit <- covered - (abs(old) <= qnorm(.975) * choices[[paste0("se_", k)]][use])
    stopifnot(nrow(row) == 1, nrow(diff_row) == 1, row$n == length(err),
              sum(covered) == row$covered, abs(mean(covered) - row$coverage) < 1e-10,
              abs(mean(err) - row$bias) < 1e-10, abs(sqrt(mean(err^2)) - row$rmse) < 1e-10,
              abs(mean(err - old) - diff_row$delta_bias) < 1e-10,
              abs(row$rmse - sqrt(mean(old^2)) - diff_row$delta_rmse) < 1e-10,
              abs(mean(delta_hit) - diff_row$delta_coverage) < 1e-10,
              abs(sd(delta_hit) / sqrt(row$n) - diff_row$delta_coverage_mcse) < 1e-10)
  }
}
retry_share <- sum((retry_fits$g[extreme$id] - 15)^2) / sum((retry_fits$g[retry_fits$passed] - 15)^2)
