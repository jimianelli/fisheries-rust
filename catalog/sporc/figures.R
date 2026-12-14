# Plot helpers for the Alaska sablefish example. Source after loading ggplot2.
.sporc_regions <- c("BS", "AI", "WGOA", "CGOA", "EGOA")

.sporc_theme <- function() {
  ggthemes::theme_few(base_size = 12) +
    theme(
      text = element_text(colour = "#14283a"),
      panel.border = element_blank(),
      panel.grid.major.y = element_line(colour = "#dce7ea", linewidth = 0.35),
      axis.text = element_text(colour = "#354f5e"),
      axis.ticks = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", colour = "#153c50", size = 11),
      legend.position = "bottom",
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.margin = margin(2, 0, 0, 0),
      panel.spacing = grid::unit(0.85, "lines"),
      plot.margin = margin(5, 9, 4, 5)
    )
}

plot_movement <- function(move) {
  m <- move |>
    dplyr::mutate(
      origin = factor(from, levels = rev(.sporc_regions)),
      destination = factor(to, levels = .sporc_regions),
      ages = factor(block, levels = 1:3, labels = c("Ages 2–7", "Ages 8–16", "Ages 17–31+")),
      label = sprintf("%.1f%%", 100 * probability),
      ink = ifelse(probability >= 0.24, "#ffffff", "#102737")
    )
  stopifnot(nrow(m) == 75L, all(table(m$origin, m$destination, m$ages) == 1L),
            all(m$probability >= 0 & m$probability <= 1),
            max(abs(tapply(m$probability, list(m$origin, m$ages), sum) - 1)) < 1e-5)

  ggplot(m, aes(destination, origin)) +
    geom_tile(aes(fill = probability), colour = "white", linewidth = 0.65) +
    geom_text(aes(label = label, colour = ink), size = 2.95) +
    scale_colour_identity() +
    scale_fill_gradientn(
      colours = c("#f3f8f8", "#c8e5e3", "#7fc1bf", "#137980", "#06535e", "#102737"),
      values = c(0, 0.05, 0.15, 0.25, 0.55, 1), limits = c(0, 1),
      breaks = c(0, 0.1, 0.25, 0.5, 0.75, 1), labels = scales::label_percent(accuracy = 1),
      guide = guide_colourbar(theme = theme(legend.key.width = grid::unit(9, "cm"),
                                           legend.key.height = grid::unit(0.35, "cm")))
    ) +
    facet_wrap(~ages, nrow = 1) +
    coord_fixed() +
    labs(x = "Destination", y = "Origin", fill = "Annual probability") +
    .sporc_theme() +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          axis.text.y = element_text(size = 9))
}

.sporc_series <- function(annual) {
  annual |>
    dplyr::mutate(ssb_est = ssb, rec_est = rec) |>
    tidyr::pivot_longer(c(ssb_est, ssb_se, rec_est, rec_se),
                        names_to = c("metric", ".value"), names_sep = "_") |>
    dplyr::mutate(
      metric = factor(metric, levels = c("ssb", "rec"),
                      labels = c("Female spawning biomass (thousand tonnes)", "Recruitment (million fish)"))
    ) |>
    dplyr::arrange(region, metric, year)
}

plot_series <- function(annual) {
  total <- annual |>
    dplyr::filter(region == "Total") |>
    .sporc_series()
  stopifnot(nrow(total) > 0L, all(is.finite(total$est) & total$est > 0),
            all(is.finite(total$se) & total$se >= 0))
  # Natural-scale SEs become approximate log-scale SEs by the delta method.
  # Use the supplied coastwide SE to retain covariance between regions.
  total <- total |>
    dplyr::mutate(half = stats::qnorm(0.975) * se / est,
                  lower = est * exp(-half), upper = est * exp(half))
  ggplot(total, aes(year, est)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = "95% interval")) +
    geom_line(aes(colour = "Coastwide estimate"), linewidth = 0.85) +
    facet_wrap(~metric, ncol = 1, scales = "free_y") +
    scale_x_continuous(breaks = seq(1960, 2020, 10), expand = expansion(mult = 0.025)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06))) +
    scale_colour_manual(NULL, values = "#065e68", guide = guide_legend(order = 1)) +
    scale_fill_manual(NULL, values = "#b9dedd", guide = guide_legend(order = 2)) +
    labs(x = NULL, y = NULL) +
    .sporc_theme() +
    theme(strip.text = element_text(hjust = 0))
}

plot_regions <- function(annual) {
  regional <- annual |>
    dplyr::filter(region %in% .sporc_regions) |>
    .sporc_series() |>
    dplyr::mutate(
      region = factor(region, levels = .sporc_regions),
      metric = factor(metric, labels = c("Female SSB (kt)", "Recruits (millions)"))
    )
  ggplot(regional, aes(year, est, colour = metric)) +
    geom_line(linewidth = 0.7) +
    facet_grid(metric ~ region, scales = "free_y", switch = "y") +
    scale_colour_manual(values = c("#065e68", "#a3411e"), guide = "none") +
    scale_x_continuous(breaks = c(1960, 1990, 2021), expand = expansion(mult = 0.1)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06))) +
    labs(x = "Year", y = NULL) +
    .sporc_theme() +
    theme(strip.placement = "outside", axis.text.x = element_text(size = 8),
          panel.spacing.x = grid::unit(0.75, "lines"),
          panel.spacing.y = grid::unit(1.2, "lines"))
}
