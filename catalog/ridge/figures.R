ridge_theme <- function() {
  ggthemes::theme_few(base_size = 12) +
    theme(panel.border = element_blank(), panel.grid.major.y = element_line(
      colour = "#dce7ea", linewidth = 0.35), axis.ticks = element_blank(),
      axis.text = element_text(colour = "#324d5a"), axis.title = element_text(colour = "#14283a"),
      strip.background = element_blank(), strip.text = element_text(face = "bold",
        colour = "#153c50", size = 12, hjust = 0),
      legend.position = "bottom", legend.background = element_blank(),
      legend.key = element_blank(), legend.title = element_blank(),
      plot.margin = margin(8, 15, 5, 6), panel.spacing = grid::unit(1.4, "lines"))
}
profile_plot <- function(profiles) {
  p <- profiles |>
    mutate(label = factor(method, c("Ordinary", "Corrected"),
                          labels = c("Ordinary  ·  failed fits", "Corrected  ·  fitted profile")))
  ggplot(p, aes(g, nll, colour = engine)) +
    geom_vline(xintercept = 15, colour = "#798890", linetype = 2) +
    geom_line(data = filter(p, engine == "RTMB"), linewidth = 0.7) +
    geom_point(data = filter(p, engine == "Rust"), shape = 1, stroke = 0.75, size = 1.9) +
    scale_colour_manual(values = c(RTMB = "#006b71", Rust = "#af431c")) +
    facet_wrap(vars(label), scales = "free", ncol = 1) +
    labs(x = "Growth per age", y = "Negative log likelihood") + ridge_theme()
}

toy_plot <- function(toy, critical, estimate, nll) {
  p <- toy |> mutate(segment = interaction(method, theta > critical))
  ggplot(p, aes(theta, rust, colour = method, group = segment)) +
    geom_vline(xintercept = critical, colour = "#647983", linetype = 2) +
    geom_line(linewidth = 1) +
    annotate("point", x = estimate, y = nll, size = 3, colour = "#006b71") +
    annotate("text", x = critical, y = 15, label = "Singularity", hjust = -0.08,
             colour = "#435c6a", size = 3.7) +
    annotate("text", x = estimate, y = 6.6, label = sprintf("θ = %.3f", estimate),
             colour = "#006b71", size = 3.7) +
    scale_colour_manual(values = c(Corrected = "#006b71", Ordinary = "#b04419")) +
    scale_x_log10(breaks = c(0.4, 0.6, 1, 2, 3, 5, 10)) +
    labs(x = "Observation standard deviation (θ, log scale)", y = "Negative log likelihood") +
    ridge_theme()
}
