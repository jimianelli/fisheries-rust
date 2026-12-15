# Keep the ten ordinary fits fixed. Recompute the best ridge fallback
# independently from the exact likelihood column of the public attempt log.
r10_trials <- read.csv("ridge10-attempts.csv", colClasses = c(nll_hex = "character"))
r10_log <- read.csv("ridge10-fits.csv")
r10_path <- read.csv("ridge10-path.csv")
r10_stats <- read.csv("ridge10-metrics.csv") |> filter(parameter %in% names(labels))
r10_delta <- read.csv("ridge10-paired.csv")
r10_checks <- read.csv("ridge10-checks.csv")
r10_first <- filter(r10_trials, start == 1L)
r10_ordinary <- filter(bd_attempts, method == "Ordinary")
r10_best <- r10_trials |> arrange(id, desc(passed), as.numeric(nll_hex), start) |>
  distinct(id, .keep_all = TRUE)
check_choices(bind_rows(r10_ordinary, r10_best), r10_log, multiple_ridge = TRUE)
r10_ok <- filter(r10_log, passed)
r10_rc <- filter(r10_log, selected == "Corrected")
r10_new <- filter(r10_ok, !bd_log$passed[id])
r10_failed <- filter(r10_log, !passed)
r10_prior <- filter(r10_rc, bd_log$passed[id])
r10_last <- tail(r10_path, 1)
stopifnot(identical(r10_trials$id, rep(1:1000, each = 10)),
          identical(r10_trials$start, rep(1:10, 1000)), all(r10_trials$method == "Corrected"),
          identical(r10_trials$hash, bd_log$hash[r10_trials$id]),
          identical(r10_first$nll_hex, filter(bd_attempts, method == "Corrected")$nll_hex),
          all(r10_best$nll_rank[r10_best$passed] == 1L),
          identical(r10_log$ridge_passes, tabulate(r10_trials$id[r10_trials$passed], 1000)),
          identical(r10_log$selected == "Ordinary", bd_log$selected == "Ordinary"),
          all(r10_ok$g > 10 & r10_ok$g < 20), all(r10_log$passed[bd_log$passed]),
          all(r10_new$selected == "Corrected"), all(r10_prior$ridge_nll_improvement >= 0),
          identical(r10_path$starts, 1:10), all(r10_path$ordinary == bd_last$ordinary),
          all(diff(r10_path$accepted) >= 0), r10_path$accepted[1] == bd_final$n,
          r10_last$corrected == nrow(r10_rc), r10_last$accepted == nrow(r10_ok),
          all(r10_new$id %in% r10_checks$id), all(r10_checks$nll_gap < 1e-7),
          all(r10_checks$gradient_gap < 1e-6), all(r10_checks$se_gap < 1e-5),
          all(r10_checks$max_gradient < 1e-4), all(r10_checks$min_eigen > 0))
r10_rows <- function(group = "Accepted", keys = c("Bounded", "Ridge10")) {
  r10_stats |> filter(sample == group, method %in% keys) |>
    arrange(match(parameter, names(labels)), match(method, keys)) |>
    mutate(method = recode(method, Bounded = "1 start", Ridge10 = "10 starts",
                           BoundedRidge = "1 start", BestRidge = "10 starts"))
}
r10_all <- r10_rows()
r10_shared <- r10_rows("Matched")
r10_fallback <- r10_rows("Fallback")
r10_only <- r10_rows("Accepted", c("BoundedRidge", "BestRidge"))
r10_growth <- filter(r10_all, parameter == "g")
r10_z <- filter(r10_all, parameter == "z")
r10_final <- r10_growth[2, ]
r10_shared_g <- filter(r10_shared, parameter == "g")
r10_delta_g <- filter(r10_delta, sample == "Matched", parameter == "g")
r10_coverage <- function(x, k, target)
  abs(x[[k]] - target) <= qnorm(.975) * x[[paste0("se_", k)]]
stopifnot(r10_final$covered == r10_last$covered, r10_final$n == nrow(r10_ok),
          all(r10_shared$n == nrow(bd_ok)), all(r10_fallback$n == nrow(r10_prior)),
          all(r10_coverage(r10_new, "g", 15)), all(r10_coverage(r10_new, "z", 1)))
for (i in which(r10_stats$method == "Ridge10")) {
  row <- r10_stats[i, ]
  d <- switch(row$sample, Accepted = r10_ok, Matched = filter(r10_log, bd_log$passed),
              Fallback = r10_prior, Recovered = r10_new)
  err <- d[[row$parameter]] - row$target
  hit <- r10_coverage(d, row$parameter, row$target)
  stopifnot(nrow(d) == row$n, sum(hit) == row$covered, abs(mean(hit) - row$coverage) < 1e-9,
            abs(mean(err) - row$bias) < 1e-9, abs(sqrt(mean(err^2)) - row$rmse) < 1e-9)
}

# Summarize how the first successful ridge start differs from the NLL winner.
r10_recovery <- r10_new |>
  left_join(r10_trials |> filter(passed) |> summarise(first = min(start), .by = id), by = "id")
r10_plot <- function(recovered) {
  points <- bind_rows(
    transmute(recovered, id, parameter = "Growth per age", estimate = g, se = se_g, target = 15),
    transmute(recovered, id, parameter = "Total mortality", estimate = z, se = se_z, target = 1)) |>
    mutate(dataset = factor(id, levels = rev(recovered$id)), low = estimate - qnorm(.975) * se,
           high = estimate + qnorm(.975) * se)
  ggplot(points, aes(x = estimate, y = dataset)) +
    geom_vline(data = distinct(points, parameter, target), aes(xintercept = target),
               linetype = "dashed", colour = "#9c4618", linewidth = .85) +
    geom_segment(aes(x = low, xend = high, yend = dataset), colour = "#006b71", linewidth = 1) +
    geom_point(colour = "#083e4b", size = 2.6) +
    facet_wrap(vars(parameter), scales = "free_x") + labs(x = NULL, y = "Dataset") +
    ridge_theme() + theme(axis.text.y = element_text(face = "bold"))
}
