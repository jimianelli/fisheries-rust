# Called by simulation_summary.R after validating every fit and pair of count hashes.
summarize_fallback <- function(fits, errors) {
  # Decide once per dataset before looking at any parameter or interval.
  decisions <- fits |>
    select(id, seed, hash, method, passed, reason) |>
    pivot_wider(names_from = method, values_from = c(passed, reason)) |>
    mutate(selected = case_when(passed_Ordinary ~ "Ordinary",
                                passed_Corrected ~ "Corrected", TRUE ~ "Neither"),
           passed = selected != "Neither") |>
    arrange(id)
  chosen <- fits |>
    semi_join(decisions, by = c("id", "method" = "selected"))
  log <- decisions |>
    left_join(select(chosen, id, code, gradient, inner_gradient, min_eigen, asymmetry,
                     all_of(names(truth)), starts_with("se_")), by = "id")
  stopifnot(identical(log$id, 1:1000), all(chosen$passed),
            nrow(chosen) == sum(log$passed), all(is.na(log$g) == !log$passed),
            all(log$passed == (log$passed_Ordinary | log$passed_Corrected)),
            all((log$selected == "Ordinary") == log$passed_Ordinary))
  # The selected fit supplies both the estimate and its own standard error.
  fallback <- errors |>
    semi_join(decisions, by = c("id", "method" = "selected")) |>
    mutate(method = "Fallback")
  all_pass <- bind_rows(errors, fallback)
  common <- all_pass |>
    filter(method != "Ordinary", id %in% decisions$id[decisions$passed_Corrected])
  rescued <- filter(fallback, id %in% decisions$id[decisions$selected == "Corrected"])
  stopifnot(all(table(common$id, common$method, common$parameter) == 1L),
            n_distinct(common$id) == sum(log$passed_Corrected),
            n_distinct(rescued$id) == sum(log$selected == "Corrected"))
  metrics <- bind_rows(mutate(all_pass, sample = "Accepted"),
                       mutate(common, sample = "Matched"),
                       mutate(rescued, sample = "Rescued")) |>
    error_summary() |>
    mutate(attempts = if_else(sample == "Accepted", nrow(log), NA_integer_),
           convergence = n / attempts, covering_per_attempt = covered / attempts)
  paired <- paired_changes(common, "Corrected", "Fallback")
  stopifnot(all(metrics$n > 1), all(is.finite(metrics$bias)), all(is.finite(metrics$rmse)),
            all(between(metrics$coverage, 0, 1)), all(paired$n == sum(log$passed_Corrected)),
            all(is.finite(as.matrix(select(paired, starts_with("delta_"))))))
  print(count(log, passed_Ordinary, passed_Corrected, selected))
  print(summarise(chosen, max_gradient = max(gradient), max_inner = max(inner_gradient),
                  min_eigen = min(min_eigen), max_asymmetry = max(asymmetry)))
  print(metrics |> filter(parameter %in% names(truth)) |>
          select(sample, method, parameter, n, bias, rmse, covered, coverage), n = Inf)
  print(paired, width = Inf)
  write.csv(log, "results/fallback-fits.csv", row.names = FALSE)
  write.csv(metrics, "results/fallback-metrics.csv", row.names = FALSE)
  write.csv(paired, "results/fallback-paired.csv", row.names = FALSE)
}
