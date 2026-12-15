# Read and validate the paired run independently of the timing results.
sim <- read.csv("sim-metrics.csv")
conv <- read.csv("sim-convergence.csv")
paired <- read.csv("sim-paired.csv")
trials <- bind_rows(read.csv("sim-fits.csv"), read.csv("sim-start.csv"))
cross <- read.csv("sim-checks.csv")
labels <- c(g = "Growth", z = "Total mortality", logsdrate = "Log size SD per age",
            meanw = "Mean log weight", logsdw = "Log SD of log weights")
methods <- c("Ordinary", "Corrected")
main <- conv |> filter(start_factor == 1.4) |> arrange(match(method, methods))
common <- unique(main$both_passed)
stopifnot(nrow(trials) == 4000, all(table(trials$method, trials$start_factor, trials$id) == 1L),
          n_distinct(trials$hash) == 1000, nrow(distinct(trials, id, hash)) == 1000,
          nrow(conv) == 4, all(conv$attempts == 1000L), all(conv$max_gradient < 1e-4),
          all(conv$min_eigen > 0), all(conv$max_asymmetry < 1e-3), all(conv$max_inner < 1e-8),
          length(common) == 1L, nrow(sim) == 56, nrow(paired) == 14, nrow(cross) == 8,
          max(cross$nll_gap) < 1e-7, max(cross$gradient_gap) < 1e-6, max(cross$mode_gap) < 1e-7)
pcent <- function(x) sprintf("%.1f%%", 100 * x)
sim_rows <- function(which_sample, multiplier = 1.4) {
  sim |> filter(sample == which_sample, start_factor == multiplier, parameter %in% names(labels)) |>
    arrange(match(parameter, names(labels)), match(method, methods))
}
accepted <- sim_rows("Accepted")
joint <- sim_rows("Both")
closer <- sim_rows("Accepted", 1.1)
growth <- filter(accepted, parameter == "g")
paired_growth <- filter(joint, parameter == "g")
alt_growth <- filter(closer, parameter == "g")
gain <- filter(paired, start_factor == 1.4, parameter == "g")
main_trials <- filter(trials, start_factor == 1.4)
base_fit <- filter(main_trials, method == "Ordinary") |> arrange(id)
donor_fit <- filter(main_trials, method == "Corrected") |> arrange(id)
pass_ids <- main_trials |> filter(passed) |> count(id) |> filter(n == 2) |> pull(id)
stopifnot(length(pass_ids) == common, all(joint$n == common), all(growth$n == main$accepted),
          identical(main$method, methods), all(main$failed_other == 0),
          all(main$attempts == main$accepted + main$failed_code + main$failed_gradient + main$failed_error))
for (dataset in list(accepted, joint, closer)) {
  for (i in seq_len(nrow(dataset))) {
    row <- dataset[i, ]
    d <- trials |> filter(start_factor == row$start_factor, method == row$method, passed)
    if (row$sample == "Both") d <- filter(d, id %in% pass_ids)
    e <- d[[row$parameter]] - row$target
    hit <- abs(e) <= qnorm(0.975) * d[[paste0("se_", row$parameter)]]
    stopifnot(nrow(d) == row$n, sum(hit) == row$covered,
              abs(mean(hit) - row$coverage) < 1e-9, abs(mean(e) - row$bias) < 1e-9,
              abs(sqrt(mean(e^2)) - row$rmse) < 1e-9)
  }
}
extreme <- main_trials |>
  filter(passed, method == "Corrected") |>
  mutate(share = (g - 15)^2 / sum((g - 15)^2)) |>
  slice_max(share, n = 2) |>
  inner_join(trials |> filter(method == "Corrected", start_factor == 1.1, passed) |>
               select(id, new_g = g, new_nll = nll), by = "id")
stopifnot(nrow(extreme) == 2, all(extreme$new_nll < extreme$nll), extreme$z[1] < 0)
sim_style <- function(tbl) {
  tbl |> tab_options(table.width = pct(100), table.font.size = px(15),
                     data_row.padding = px(5), column_labels.font.weight = "bold")
}
sim_table <- function(x, heading = "Laplace") {
  shaded <- which(x$parameter %in% names(labels)[c(1, 3, 5)])
  x |>
    mutate(parameter = if_else(duplicated(parameter), "", unname(labels[parameter])),
           coverage = pcent(coverage), bias = sprintf("%+.4f", bias),
           rmse = sprintf("%.4f", rmse)) |>
    select(parameter, method, bias, rmse, coverage) |>
    gt() |> cols_label(parameter = "Parameter", method = heading, bias = "Bias",
                       rmse = "RMSE", coverage = "Coverage") |>
    cols_align("right", columns = c(bias, rmse, coverage)) |>
    tab_style(style = cell_fill(color = "#e9f3f4"), locations = cells_body(rows = shaded)) |>
    sim_style()
}
coverage_plot <- function(x) {
  p <- x |>
    mutate(method = factor(method, levels = methods),
           pos = 6 - match(parameter, names(labels)) + if_else(method == "Ordinary", 0.13, -0.13))
  ggplot(p, aes(coverage, pos, colour = method, shape = method)) +
    geom_vline(xintercept = 0.95, linewidth = 0.6, linetype = "dashed", colour = "#526477") +
    geom_segment(aes(x = coverage_lo, xend = coverage_hi, yend = pos), linewidth = 0.9) +
    geom_point(size = 3) +
    scale_colour_manual(values = c(Ordinary = "#475f88", Corrected = "#b44516")) +
    scale_shape_manual(values = c(Ordinary = 16, Corrected = 17)) +
    scale_y_continuous(breaks = 5:1, labels = unname(labels), limits = c(0.55, 5.45)) +
    scale_x_continuous(labels = scales::label_percent(accuracy = 1),
                       breaks = seq(0.4, 1, 0.1), limits = c(0.4, 1)) +
    labs(x = "Share of 95% intervals containing the true value", y = NULL) +
    ridge_theme() +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#dce7ea", linewidth = 0.35))
}
