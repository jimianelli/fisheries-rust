# Pass flags come from the original fits on identical counts. Keep the full
# winning row, so an ordinary estimate always has its own ordinary covariance.
summarize_sequence <- function(ordinary, corrected, fixed, modes) {
  choose_fit <- function(second, strategy) {
    eligible <- !ordinary$passed & second$source != "Fallback"
    selected <- case_when(ordinary$passed ~ "Ordinary",
                          eligible & second$passed ~ "Retry",
                          corrected$passed ~ "Corrected", TRUE ~ "Failed")
    take <- function(rows, stage) {
      rows[selected == stage, ] |>
        select(id, code, gradient, inner_gradient, min_eigen, asymmetry,
               all_of(names(truth)), starts_with("se_"))
    }
    values <- bind_rows(take(ordinary, "Ordinary"), take(second, "Retry"),
                        take(corrected, "Corrected"))
    data.frame(id = ordinary$id, seed = ordinary$seed, hash = ordinary$hash,
               start_factor = ordinary$start_factor, method = strategy,
               ordinary_reason = ordinary$reason, corrected_reason = corrected$reason,
               retry_start = case_when(ordinary$passed ~ "Skipped", !eligible ~ "Unavailable",
                                       TRUE ~ second$source),
               retry_reason = ifelse(eligible, second$reason, NA_character_),
               selected, passed = selected != "Failed") |>
      left_join(values, by = "id")
  }
  log <- bind_rows(choose_fit(fixed, "Retry"), choose_fit(modes, "RetryHaul"))
  stopifnot(nrow(log) == 2000L, all(table(log$id, log$method) == 1L),
            all((log$selected == "Ordinary") == ordinary$passed[log$id]),
            all(is.na(log$g) == !log$passed),
            all(log$selected != "Corrected" | corrected$passed[log$id]))
  accepted <- filter(log, passed)
  stopifnot(all(accepted$code == 0), all(accepted$gradient < 1e-4),
            all(accepted$inner_gradient < 1e-8), all(accepted$min_eigen > 0),
            all(accepted$asymmetry < 1e-3))
  # Compare with going directly to the corrected fit after an ordinary failure.
  direct <- bind_rows(filter(ordinary, passed), corrected[!ordinary$passed, ]) |>
    arrange(id) |> mutate(method = "Fallback")
  errors <- bind_rows(ordinary, corrected, direct, log) |> fit_errors()
  variants <- unique(log$method)
  matched <- function(key, changed = FALSE) {
    ids <- log |> filter(method == key, passed, direct$passed[id])
    if (changed) ids <- filter(ids, selected == "Retry")
    filter(errors, method %in% c("Fallback", key), id %in% ids$id)
  }
  changes <- map_dfr(variants, function(key) {
    pairs <- matched(key)
    stopifnot(all(table(pairs$id, pairs$parameter, pairs$method) == 1L))
    paired_changes(pairs, "Fallback", key) |> mutate(method = key, .before = 1)
  })
  replaced <- map_dfr(variants, function(key)
    matched(key, changed = TRUE) |> mutate(sample = paste0("Changed", key)))
  metrics <- bind_rows(mutate(errors, sample = "Accepted"), replaced) |>
    error_summary() |>
    mutate(attempts = if_else(sample == "Accepted", nrow(ordinary), NA_integer_),
           convergence = n / attempts, covering_per_attempt = covered / attempts)
  stopifnot(all(metrics$n > 1), all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)),
            all(between(metrics$coverage, 0, 1)),
            all(is.finite(as.matrix(select(changes, starts_with("delta_"))))))
  print(count(log, method, retry_start, selected))
  print(accepted |> group_by(method) |>
          summarise(max_gradient = max(gradient), max_inner = max(inner_gradient),
                    min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
  print(metrics |> filter(parameter %in% names(truth), sample == "Accepted") |>
          select(method, parameter, n, bias, rmse, covered, coverage), n = Inf)
  print(changes, width = Inf)
  write.csv(log, "results/sequence-fits.csv", row.names = FALSE)
  write.csv(metrics, "results/sequence-metrics.csv", row.names = FALSE)
  write.csv(changes, "results/sequence-paired.csv", row.names = FALSE)
}
