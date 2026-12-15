# Check every selected row against the ordinary attempt log or the corrected fit.
ms_attempts <- read.csv("multistart-attempts.csv", colClasses = c(nll_hex = "character"))
ms_design <- read.csv("multistart-starts.csv")
ms_log <- read.csv("multistart-fits.csv")
ms_path <- read.csv("multistart-path.csv")
ms_stats <- read.csv("multistart-metrics.csv") |> filter(parameter %in% names(labels))
ms_delta <- read.csv("multistart-paired.csv") |> filter(parameter %in% names(labels))
ms_check <- read.csv("multistart-checks.csv")
ms_ok <- filter(ms_log, passed)
ms_wins <- ms_attempts |> filter(passed) |> arrange(id, as.numeric(nll_hex), start) |> distinct(id, .keep_all = TRUE)
ms_used <- filter(ms_log, selected == "Ordinary")
ms_rc <- filter(ms_log, selected == "Corrected")
stopifnot(identical(ms_design$start, 1:10), identical(ms_path$starts, 1:10),
          nrow(ms_attempts) == 10000, all(table(ms_attempts$id, ms_attempts$start) == 1),
          identical(ms_attempts$hash, ms_log$hash[ms_attempts$id]),
          identical(ms_log$hash, base_fit$hash), identical(ms_log$id, 1:1000),
          all(ms_attempts$method == "Ordinary"), identical(ms_used$id, ms_wins$id),
          identical(ms_used$start, ms_wins$start), all(ms_wins$nll_rank == 1),
          all(ms_log$ordinary_passes == tabulate(ms_attempts$id[ms_attempts$passed], 1000)),
          identical(ms_log$passed, ms_log$ordinary_passes > 0 | donor_fit$passed),
          all(ms_rc$ordinary_passes == 0), all(donor_fit$passed[ms_rc$id]),
          all(ms_ok$code == 0), all(ms_ok$gradient < 1e-4), all(ms_ok$inner_gradient < 1e-8),
          all(ms_ok$min_eigen > 0), all(ms_ok$asymmetry < 1e-3),
          nrow(ms_used) == ms_path$ordinary[10], nrow(ms_rc) == ms_path$corrected[10],
          nrow(ms_ok) == ms_path$accepted[10], all(ms_log$passed[retry_fits$passed]))
for (k in c("nll", names(labels), paste0("se_", names(labels)))) {
  stopifnot(identical(ms_used[[k]], ms_wins[[k]]),
            identical(ms_rc[[k]], donor_fit[[k]][ms_rc$id]))
}
ms_rows <- function(keys, group = "Accepted") {
  ms_stats |> filter(sample == group, method %in% keys) |>
    arrange(match(parameter, names(labels)), match(method, keys)) |>
    mutate(method = recode(method, Multi = "10 starts", BestOrdinary = "No fallback",
                           First = "First pass"))
}
ms_all <- ms_rows(c("Retry", "Multi"))
ms_shared <- ms_rows(c("Retry", "Multi"), "Matched")
ms_before <- ms_rows(c("BestOrdinary", "Multi"))
ms_growth <- ms_rows(c("Ordinary", "Corrected", "Fallback", "Retry", "Multi")) |>
  filter(parameter == "g")
ms_final <- filter(ms_growth, method == "10 starts")
ms_matched <- filter(ms_shared, parameter == "g")
ms_first <- filter(ms_stats, sample == "Accepted", method == "First", parameter == "g")
ms_gain <- filter(ms_delta, reference == "Retry", parameter == "g")
ms_errors <- ms_ok |>
  mutate(share = (g - 15)^2 / sum((g - 15)^2), retry_g = retry_fits$g[id]) |>
  slice_max(share, n = 4)
stopifnot(nrow(ms_stats) == 45, nrow(ms_delta) == 10, all(ms_shared$n == hybrid$n),
          ms_final$n == nrow(ms_ok), ms_final$covered == ms_path$covered[10],
          all(ms_errors$selected == "Ordinary"), all(ms_errors$start == 9),
          identical(ms_errors$id, ms_check$id), all(ms_check$nll_gap < 1e-7),
          all(ms_check$gradient_gap < 1e-6), all(ms_check$se_gap < 1e-5),
          all(ms_check$max_gradient < 1e-4), all(ms_check$min_eigen > 0))
for (k in names(labels)) {
  stat <- filter(ms_stats, sample == "Accepted", method == "Multi", parameter == k)
  err <- ms_ok[[k]] - stat$target
  hit <- abs(err) <= qnorm(.975) * ms_ok[[paste0("se_", k)]]
  stopifnot(abs(mean(err) - stat$bias) < 1e-9, abs(sqrt(mean(err^2)) - stat$rmse) < 1e-9,
            sum(hit) == stat$covered, abs(mean(hit) - stat$coverage) < 1e-9)
}
ms_plot <- function(path) {
  series <- bind_rows(
    transmute(path, starts, panel = "Ordinary fits passing out of 1,000",
              value = ordinary, tag = as.character(ordinary)),
    transmute(path, starts, panel = "Growth RMSE after ridge fallback",
              value = rmse, tag = sprintf("%.3f", rmse))) |>
    mutate(panel = factor(panel, levels = unique(panel)),
           label_x = starts + case_when(starts == 2 & value < 1 ~ .20,
                                       starts == 8 & value < 1 ~ -.25, TRUE ~ 0))
  ggplot(series, aes(starts, value, colour = panel)) +
    geom_line(linewidth = 1) + geom_point(size = 2.8) +
    geom_text(data = filter(series, starts %in% c(1, 2, 5, 8, 10)),
              aes(x = label_x, label = tag), vjust = -1, size = 3.6, fontface = "bold") +
    facet_wrap(vars(panel), ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c("#006b71", "#a23d12"), guide = "none") +
    scale_x_continuous(breaks = 1:10) +
    scale_y_continuous(expand = expansion(mult = c(.1, .3))) +
    labs(x = "Number of starting vectors tried in the listed order", y = NULL) + ridge_theme()
}
