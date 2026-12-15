# Shared definitions for the original fits and the selection rules.
z95 <- qnorm(0.975)

# Wilson limits reflect Monte Carlo uncertainty of each observed proportion.
wilson <- function(p, n, sign) {
  (p + z95^2/(2*n) + sign*z95*sqrt(p*(1-p)/n + z95^2/(4*n^2))) / (1 + z95^2/n)
}

# Bias and RMSE are on the five fitted scales. Also report the two SDs in
# original units with monotone back-transformed intervals.
fit_errors <- function(all_fits) {
  long <- map_dfr(names(truth), function(k) {
    all_fits |>
      filter(passed) |>
      transmute(start_factor, method, id, across(any_of("both")), parameter = k, target = truth[[k]],
                estimate = .data[[k]], se = .data[[paste0("se_", k)]],
                covered = abs(estimate - target) <= z95 * se)
  })
  bind_rows(long, long |>
      filter(parameter %in% c("logsdrate", "logsdw")) |>
      mutate(parameter = sub("^log", "", parameter),
             estimate = exp(estimate), target = exp(target), se = NA_real_)) |>
    mutate(err = estimate - target, sq = err^2)
}

error_summary <- function(samples) samples |>
  group_by(start_factor, sample, method, parameter, target) |>
  summarise(n = n(), mean_estimate = mean(estimate), bias = mean(err), rmse = sqrt(mean(sq)),
            bias_mcse = sd(err) / sqrt(n), rmse_mcse = sd(sq) / (2 * rmse * sqrt(n)),
            median_error = median(err), median_abs_error = median(abs(err)),
            covered = sum(covered), coverage = covered/n,
            coverage_lo = wilson(coverage, n, -1), coverage_hi = wilson(coverage, n, 1),
            .groups = "drop")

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

# Multistart comparisons preserve exact NLLs through CSV round trips.
read_attempts <- function(path) {
  read.csv(path, colClasses = c(nll_hex = "character", nll = "character")) |>
    mutate(nll_text = nll, nll = as.numeric(nll_hex)) |> arrange(id, start)
}

passing_starts <- function(attempts) {
  stopifnot(all(attempts$passed == !is.na(attempts$nll_rank)))
  valid <- filter(attempts, passed)
  stopifnot(all(is.finite(valid$nll)))
  rank_check <- valid |> arrange(id, nll_rank) |> group_by(id) |>
    summarise(complete = all(nll_rank == seq_len(n())), ordered = identical(order(nll, start), seq_len(n())),
              .groups = "drop")
  stopifnot(all(rank_check$complete), all(rank_check$ordered))
  valid
}

start_path <- function(runs) imap_dfr(runs, function(d, k) {
  ok <- filter(d, passed)
  err <- ok$g - truth[["g"]]
  data.frame(starts = k, ordinary = sum(d$selected == "Ordinary"),
             corrected = sum(d$selected == "Corrected"), failed = sum(!d$passed),
             accepted = nrow(ok), convergence = mean(d$passed), bias = mean(err),
             rmse = sqrt(mean(err^2)), covered = sum(abs(err) <= z95 * ok$se_g),
             coverage = mean(abs(err) <= z95 * ok$se_g))
})
