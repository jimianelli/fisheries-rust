# Compare the two ten-start rules on the same count matrices. Rebuild the
# constrained choices from the exact likelihoods in the published log.
pos_attempts <- read.csv("positive-attempts.csv", colClasses = c(nll_hex = "character"))
pos_log <- read.csv("positive-fits.csv")
pos_path <- read.csv("positive-path.csv")
pos_stats <- read.csv("positive-metrics.csv") |> filter(parameter %in% names(labels))
pos_delta <- read.csv("positive-paired.csv")
pos_check <- read.csv("positive-checks.csv")
pos_ord <- filter(pos_attempts, method == "Ordinary")
pos_ridge <- filter(pos_attempts, method == "Corrected")
pos_wins <- pos_ord |> filter(passed) |> arrange(id, as.numeric(nll_hex), start) |>
  distinct(id, .keep_all = TRUE)
pos_used <- filter(pos_log, selected == "Ordinary")
pos_rc <- filter(pos_log, selected == "Corrected")
pos_ok <- filter(pos_log, passed)
pos_both <- which(pos_log$passed & ms_log$passed)
pos_stops <- filter(pos_attempts, reason == "Mortality boundary")
stopifnot(identical(pos_log$id, 1:1000), identical(pos_log$hash, ms_log$hash),
          identical(pos_log$seed, ms_log$seed), identical(pos_attempts$hash, pos_log$hash[pos_attempts$id]),
          nrow(pos_ord) == 10000, all(table(pos_ord$id, pos_ord$start) == 1),
          identical(pos_ridge$id, 1:1000), all(pos_ridge$start == 1), all(is.na(pos_ridge$nll_rank)),
          identical(pos_used$id, pos_wins$id), identical(pos_used$start, pos_wins$start),
          all(pos_wins$nll_rank == 1), all(pos_log$ordinary_passes == tabulate(pos_ord$id[pos_ord$passed], 1000)),
          identical(pos_log$passed, pos_log$ordinary_passes > 0 | pos_ridge$passed),
          all(pos_rc$ordinary_passes == 0), all(pos_ridge$passed[pos_rc$id]),
          all(pos_ok$code == 0), all(pos_ok$z > 1e-8), all(pos_ok$gradient < 1e-4),
          all(pos_ok$inner_gradient < 1e-8), all(pos_ok$min_eigen > 0), all(pos_ok$asymmetry < 1e-3),
          all(!pos_stops$passed), all(pos_stops$gradient >= 1e-4),
          nrow(pos_used) == pos_path$ordinary[10], nrow(pos_rc) == pos_path$corrected[10],
          nrow(pos_ok) == pos_path$accepted[10], all(pos_delta$n == length(pos_both)),
          all(pos_check$nll_gap < 1e-7), all(pos_check$gradient_gap < 1e-6),
          all(pos_check$se_gap < 1e-5), all(pos_check$min_eigen > 0))
for (k in c("nll", names(labels), paste0("se_", names(labels)))) {
  stopifnot(identical(pos_used[[k]], pos_wins[[k]]),
            identical(pos_rc[[k]], pos_ridge[[k]][pos_rc$id]))
}
for (i in which(pos_stats$method %in% c("Multi", "Positive"))) {
  row <- pos_stats[i, ]
  d <- if (row$method == "Multi") ms_log else pos_log
  d <- if (row$sample == "Matched") d[pos_both, ] else filter(d, passed)
  err <- d[[row$parameter]] - row$target
  hit <- abs(err) <= qnorm(.975) * d[[paste0("se_", row$parameter)]]
  stopifnot(nrow(d) == row$n, abs(mean(err) - row$bias) < 1e-9,
            abs(sqrt(mean(err^2)) - row$rmse) < 1e-9,
            sum(hit) == row$covered, abs(mean(hit) - row$coverage) < 1e-9)
}
pos_rows <- function(keys, group = "Accepted") {
  pos_stats |> filter(sample == group, method %in% keys) |>
    arrange(match(parameter, names(labels)), match(method, keys)) |>
    mutate(method = recode(method, Multi = "Free Z", Positive = "Z > 0",
                           BestPositive = "Ordinary", PositiveRidge = "Ridge"))
}
pos_all <- pos_rows(c("Multi", "Positive"))
pos_shared <- pos_rows(c("Multi", "Positive"), "Matched")
pos_single <- pos_rows(c("BestPositive", "PositiveRidge"))
pos_growth <- filter(pos_all, parameter == "g")
pos_final <- pos_growth[2, ]
pos_matched <- filter(pos_shared, parameter == "g")
pos_mortality <- filter(pos_all, parameter == "z")
pos_changes <- filter(pos_delta, parameter == "g")
pos_cases <- ms_errors |> transmute(id, old_g = g, old_z = z, method = pos_log$selected[id],
                                   new_g = pos_log$g[id], new_z = pos_log$z[id])
pos_worst <- pos_ok |> mutate(share = (g-15)^2 / sum((g-15)^2)) |> slice_max(share, n = 1)
pos_example <- read.csv("positive-example.csv")
pos_alt <- filter(pos_ridge, id == pos_worst$id)
pos_counts <- filter(pos_example, method == "Generated")
stopifnot(nrow(pos_example) == 300, all(pos_example$id == pos_worst$id),
          all(table(pos_example$size, pos_example$method) == 1),
          all(pos_example$observed == pos_counts$observed[pos_example$size]),
          all(abs(pos_example$expected - rowSums(pos_example[paste0("age",1:4)])) < 1e-9),
          all(pos_example$g[pos_example$method == "Ordinary"] == pos_worst$g),
          all(pos_example$g[pos_example$method == "Corrected"] == pos_alt$g),
          pos_alt$passed, pos_worst$ordinary_passes == 1, pos_worst$start == 9,
          all(pos_cases$id %in% pos_check$id), all(pos_cases$method[pos_cases$old_z < 0] == "Corrected"))
age_plot <- function(d) {
  totals <- d |>
    mutate(panel = factor(method, levels = c("Generated", "Ordinary", "Corrected"),
                          labels = c("Simulation", "Ordinary fit selected by the rule", "Ridge fit for comparison")),
           panel = sprintf("%s     ·     Growth %.2f     ·     Mortality %.2f", panel, g, z),
           panel = factor(panel, levels = unique(panel)))
  parts <- totals |> tidyr::pivot_longer(age1:age4, names_to = "age", values_to = "count") |>
    mutate(age = sub("age", "Age ", age))
  ggplot(totals, aes(size)) +
    geom_area(data = parts, aes(y = count, fill = age), stat = "identity",
              position = position_stack(reverse = TRUE), alpha = .91) +
    geom_point(aes(y = observed), size = 1.2, colour = "#122733") +
    facet_wrap(vars(panel), ncol = 1) +
    scale_fill_manual(values = c("#23817e", "#ecae50", "#76649e", "#bc5439")) +
    scale_x_continuous(breaks = seq(0, 100, 10), expand = expansion(mult = .015)) +
    scale_y_continuous(expand = expansion(mult = c(.01,.04))) +
    labs(x = "Size class", y = "Fish across 100 hauls") + ridge_theme() +
    theme(panel.spacing = grid::unit(.9, "lines"), strip.text = element_text(size = 11),
          legend.margin = margin(0,0,0,0))
}
