# Match every retry to a passing bounded ridge fit and verify the final decisions.
ar_read <- function(part, ...) read.csv(paste0("allretry-", part, ".csv"), ...)
ar_donors <- filter(r10_trials, passed, id %in% r10_rc$id)
ar_fit <- ar_read("fits")
ar_full <- ar_read("haul-fits")
ar_stats <- ar_read("metrics") |> filter(parameter %in% names(labels))
ar_changes <- ar_read("paired")
ar_checks <- ar_read("checks")
ar_attempts <- function(part, selected, init) {
  x <- ar_read(part, colClasses = c(nll_hex = "character", donor_nll_hex = "character"))
  winners <- x |> filter(passed) |> arrange(id, as.numeric(nll_hex), donor_start) |>
    distinct(id, .keep_all = TRUE)
  check <- filter(ar_checks, initialization == init)
  nominal <- filter(x, code == 0L)
  keep <- selected$selected == "Retry"
  stopifnot(identical(x$id, ar_donors$id), identical(x$hash, ar_donors$hash),
            identical(x$seed, ar_donors$seed), identical(x$donor_start, ar_donors$start),
            identical(x$donor_rank, ar_donors$nll_rank), identical(x$donor_nll_hex, ar_donors$nll_hex),
            all(x$method == "Ordinary"), all(x$passed == !is.na(x$nll_rank)),
            identical(check$id, nominal$id), identical(check$donor_start, nominal$donor_start),
            identical(check$passed, nominal$passed), identical(selected$id, r10_log$id),
            identical(selected$hash, r10_log$hash), identical(selected$passed, r10_log$passed),
            identical(selected$retry_attempts, tabulate(x$id, 1000)),
            identical(selected$retry_passes, tabulate(x$id[x$passed], 1000)),
            identical(selected$id[keep], winners$id), all(winners$nll_rank == 1L),
            identical(selected$start[keep], winners$donor_start),
            identical(selected$selected[!keep], r10_log$selected[!keep]))
  for (k in names(labels))
    stopifnot(all(abs(x[[paste0("start_", k)]] - ar_donors[[k]]) < 1e-12))
  for (k in c(names(labels), paste0("se_", names(labels)), "gradient", "inner_gradient",
              "min_eigen", "asymmetry", "code", "nll"))
    stopifnot(identical(selected[[k]][keep], winners[[k]]),
              identical(selected[[k]][!keep], r10_log[[k]][!keep]))
  x
}
ar_fixed <- ar_attempts("attempts", ar_fit, "Fixed")
ar_haul <- ar_attempts("haul", ar_full, "Haul")
ar_n <- nrow(ar_fixed)
ar_ids <- n_distinct(ar_fixed$id)
ar_ok <- filter(ar_haul, passed)
ar_case <- filter(ar_full, selected == "Retry")
ar_zero <- filter(ar_fixed, code == 0)
ar_best <- filter(ar_fixed, donor_rank == 1L)
ar_close <- slice_min(ar_zero, gradient, n = 1, with_ties = FALSE)
stopifnot(identical(ar_best$id, rt10_trials$id), identical(ar_best$reason, rt10_trials$reason),
          all(ar_fixed$mode_start_norm == 0), all(ar_haul$mode_start_norm > 0),
          !any(ar_fixed$passed), nrow(ar_case) == 1L, all(ar_ok$id == ar_case$id),
          all(ar_zero$gradient >= 1e-4), all(ar_zero$asymmetry >= 1e-3),
          all(ar_checks$nll_gap < 1e-7), all(abs(ar_checks$gradient - ar_checks$rtmb_gradient) < 1e-6),
          all(ar_checks$se_gap[ar_checks$passed] < 1e-5),
          all(as.matrix(filter(ar_changes, method == "AllRetry") |> select(starts_with("delta_"))) == 0))
for (i in seq_len(nrow(ar_stats))) {
  s <- ar_stats[i, ]
  d <- if (s$method == "AllRetryHaul") ar_full else ar_fit
  d <- filter(d, passed, s$sample == "Accepted" | retry_attempted)
  e <- d[[s$parameter]] - s$target
  hit <- r10_coverage(d, s$parameter, s$target)
  stopifnot(nrow(d) == s$n, sum(hit) == s$covered, abs(mean(hit) - s$coverage) < 1e-10,
            abs(mean(e) - s$bias) < 1e-10, abs(sqrt(mean(e^2)) - s$rmse) < 1e-10)
}
ar_rows <- function(group) {
  ar_stats |> filter(sample == group, method %in% c("AllRetry", "AllRetryHaul")) |>
    arrange(match(parameter, names(labels)), method) |>
    mutate(method = if_else(method == "AllRetry", "Five", "+ hauls"))
}
ar_all <- ar_rows("Accepted")
ar_subset <- ar_rows("Retried")
ar_g <- filter(ar_all, parameter == "g")
ar_z <- filter(ar_all, parameter == "z")
ar_span <- diff(range(as.numeric(ar_ok$nll_hex)))
ar_groups <- ar_haul |> filter(id == ar_case$id) |> arrange(donor_rank) |>
  summarise(ranks = paste0(min(donor_rank), "–", max(donor_rank)), n = n(),
            growth = mean(start_g), mortality = mean(start_z), count = sum(passed), .by = passed)
stopifnot(nrow(ar_groups) == 2, identical(ar_groups$ranks, c("1–5", "6–10")),
          all(ar_g$n == r10_final$n), all(ar_g$covered == r10_final$covered),
          ar_span < 1e-9, all(ar_ok$gradient < 1e-4), all(ar_ok$min_eigen > 0))
