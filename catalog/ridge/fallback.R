# Reconstruct the choice directly from the two original attempts on each dataset.
choices <- read.csv("fallback-fits.csv")
rule_metrics <- read.csv("fallback-metrics.csv") |>
  filter(parameter %in% names(labels)) |>
  arrange(match(parameter, names(labels)), match(method, c("Ordinary", "Corrected", "Fallback")))
rule_delta <- read.csv("fallback-paired.csv") |> filter(parameter %in% names(labels))
expected <- ifelse(base_fit$passed, "Ordinary", ifelse(donor_fit$passed, "Corrected", "Neither"))
kept <- filter(choices, passed)
stopifnot(identical(choices$id, 1:1000), identical(choices$hash, base_fit$hash),
          identical(choices$hash, donor_fit$hash), identical(choices$selected, expected),
          identical(choices$passed, expected != "Neither"), all(kept$code == 0),
          all(kept$gradient < 1e-4), all(kept$min_eigen > 0), all(kept$inner_gradient < 1e-8),
          all(kept$asymmetry < 1e-3), nrow(rule_metrics) == 30, nrow(rule_delta) == 5)
for (key in c(names(labels), paste0("se_", names(labels)))) {
  ref <- ifelse(base_fit$passed, base_fit[[key]], ifelse(donor_fit$passed, donor_fit[[key]], NA_real_))
  stopifnot(identical(choices[[key]], ref))
}
rule_all <- filter(rule_metrics, sample == "Accepted")
rule_shared <- filter(rule_metrics, sample == "Matched")
rule_rescue <- filter(rule_metrics, sample == "Rescued")
rule_growth <- filter(rule_all, parameter == "g")
hybrid <- filter(rule_growth, method == "Fallback")
shared_growth <- filter(rule_shared, parameter == "g")
effect_g <- filter(rule_delta, parameter == "g")
low_coverage <- filter(rule_all, method == "Fallback") |> slice_min(coverage, n = 1)
rescued_n <- sum(expected == "Corrected")
stopifnot(all(rule_growth$n == c(main$accepted, nrow(kept))),
          all(rule_shared$n == main$accepted[2]), all(rule_rescue$n == rescued_n),
          all(rule_delta$n == main$accepted[2]))
for (i in seq_len(nrow(rule_metrics))) {
  row <- rule_metrics[i, ]
  d <- switch(row$method, Ordinary = filter(base_fit, passed), Corrected = filter(donor_fit, passed),
              Fallback = kept)
  if (row$sample == "Matched") d <- filter(d, id %in% donor_fit$id[donor_fit$passed])
  if (row$sample == "Rescued") d <- filter(d, selected == "Corrected")
  e <- d[[row$parameter]] - row$target
  covered <- abs(e) <= qnorm(0.975) * d[[paste0("se_", row$parameter)]]
  stopifnot(length(e) == row$n, abs(mean(e) - row$bias) < 1e-9,
            abs(sqrt(mean(e^2)) - row$rmse) < 1e-9, sum(covered) == row$covered,
            abs(mean(covered) - row$coverage) < 1e-9)
}
growth_hit <- function(df) abs(df$g - 15) <= qnorm(0.975) * df$se_g
change <- (growth_hit(choices) - growth_hit(donor_fit))[donor_fit$passed]
stopifnot(abs(mean(change) - effect_g$delta_coverage) < 1e-9,
          abs(sd(change) / sqrt(length(change)) - effect_g$delta_coverage_mcse) < 1e-9,
          all(choices$selected[extreme$id] == "Corrected"))
extreme_share <- sum((choices$g[extreme$id] - 15)^2) / sum((kept$g - 15)^2)

coverage_change_plot <- function(delta, breaks = seq(0, 15, 3), gap = 0.3) {
  points <- delta |>
    mutate(y = 6 - match(parameter, names(labels)), gain = 100 * delta_coverage,
           margin = qnorm(.975) * 100 * delta_coverage_mcse)
  ggplot(points, aes(gain, y)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#526477") +
    geom_segment(aes(x = gain - margin, xend = gain + margin, yend = y),
                 colour = "#358085", linewidth = 1.1) +
    geom_point(size = 3.3, colour = "#123e52") +
    geom_text(aes(x = gain + margin + gap, label = sprintf("%+.1f", gain)),
              hjust = 0, colour = "#123e52", fontface = "bold", size = 3.7) +
    scale_y_continuous(breaks = 5:1, labels = unname(labels), limits = c(0.55, 5.45)) +
    scale_x_continuous(breaks = breaks, expand = expansion(mult = c(.04, .14))) +
    labs(x = "Change in coverage (percentage points)", y = NULL) + ridge_theme() +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#dce7ea", linewidth = .35))
}
