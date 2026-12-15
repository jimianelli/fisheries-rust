# Growth 10 to 20, with the same positive mortality rule and count matrices.
bd_design <- read.csv("bounded-starts.csv")
bd_attempts <- read.csv("bounded-attempts.csv", colClasses = c(nll_hex = "character"))
bd_control_attempts <- read.csv("bounded-control-attempts.csv", colClasses = c(nll_hex = "character"))
bd_log <- read.csv("bounded-fits.csv")
bd_control <- read.csv("bounded-control-fits.csv")
bd_path <- read.csv("bounded-path.csv")
bd_stats <- read.csv("bounded-metrics.csv") |> filter(parameter %in% names(labels))
bd_delta <- read.csv("bounded-paired.csv")
bd_checks <- read.csv("bounded-checks.csv")
bd_ok <- filter(bd_log, passed)
bd_final <- filter(bd_stats, method == "Bounded", parameter == "g", sample == "Accepted")
bd_last <- tail(bd_path, 1)
bd_stops <- filter(bd_attempts, g %in% c(10, 20) | z == 1e-8)
bd_common <- which(pos_log$passed & bd_log$passed)
bd_fixed <- which(bd_control$passed & bd_log$passed)
stopifnot(sum(bd_design != ms_design) == 1, ms_design$g[1] == 21, bd_design$g[1] == 20,
          all(between(bd_design$g, 10, 20)), nrow(bd_attempts) == 11000,
          nrow(bd_control_attempts) == 2000, all(bd_control_attempts$start == 1),
          all(bd_ok$g > 10 & bd_ok$g < 20), all(!bd_stops$passed),
          all(bd_stops$gradient >= 1e-4), all(bd_stops$method == "Ordinary"),
          nrow(bd_ok) == bd_last$accepted, nrow(bd_ok) == bd_final$n,
          bd_last$ordinary == sum(bd_log$selected == "Ordinary"),
          bd_last$corrected == sum(bd_log$selected == "Corrected"),
          bd_last$covered == bd_final$covered, all(bd_checks$nll_gap < 1e-7),
          all(bd_checks$gradient_gap < 1e-6), all(bd_checks$se_gap < 1e-5),
          all(bd_checks$max_gradient < 1e-4), all(bd_checks$min_eigen > 0))
# Independently sort passing ordinary fits and check both sets of decisions.
check_choices <- function(attempts, decisions, multiple_ridge = FALSE) {
  ordinary <- filter(attempts, method == "Ordinary")
  ridge <- filter(attempts, method == "Corrected")
  winners <- ordinary |> filter(passed) |> arrange(id, as.numeric(nll_hex), start) |>
    distinct(id, .keep_all = TRUE)
  used <- filter(decisions, selected == "Ordinary")
  rc <- filter(decisions, selected == "Corrected")
  ok <- filter(decisions, passed)
  stopifnot(identical(decisions$id, 1:1000), identical(decisions$hash, pos_log$hash),
            identical(attempts$hash, decisions$hash[attempts$id]),
            identical(attempts$seed, decisions$seed[attempts$id]),
            identical(ridge$id, 1:1000),
            if (multiple_ridge) identical(rc$start, ridge$start[rc$id]) else all(ridge$start == 1L),
            all(table(ordinary$id, ordinary$start) == 1L), nrow(ordinary) == 10000L,
            identical(used$id, winners$id), identical(used$start, winners$start),
            all(decisions$ordinary_passes == tabulate(ordinary$id[ordinary$passed], 1000)),
            all(rc$ordinary_passes == 0), all(ridge$passed[rc$id]),
            identical(decisions$passed, decisions$ordinary_passes > 0 | ridge$passed),
            all(ok$code == 0), all(ok$gradient < 1e-4), all(ok$inner_gradient < 1e-8),
            all(ok$min_eigen > 0), all(ok$asymmetry < 1e-3), all(ok$z > 1e-8))
  for (k in c("nll", names(labels), paste0("se_", names(labels)))) {
    stopifnot(identical(used[[k]], winners[[k]]), identical(rc[[k]], ridge[[k]][rc$id]))
  }
}
check_choices(bd_attempts, bd_log)
check_choices(bind_rows(bd_control_attempts, filter(pos_ord, start > 1)), bd_control)

bd_rows <- function(keys, group = "Accepted") {
  bd_stats |> filter(sample == group, method %in% keys) |>
    arrange(match(parameter, names(labels)), match(method, keys)) |>
    mutate(method = recode(method, Positive = "Z only", Bounded = "Both", Control = "Start at 20",
                           BestBounded = "Ordinary", BoundedRidge = "Ridge"))
}
bd_all <- bd_rows(c("Positive", "Bounded"))
bd_matched <- bd_rows(c("Positive", "Bounded"), "Matched")
bd_adjusted <- bd_rows(c("Control", "Bounded"), "SameStart")
bd_separate <- bd_rows(c("BestBounded", "BoundedRidge"))
bd_growth <- bd_rows(c("Positive", "Control", "Bounded")) |> filter(parameter == "g")
bd_mortality <- filter(bd_all, parameter == "z")
bd_growth_pair <- filter(bd_matched, parameter == "g")
bd_same_pair <- filter(bd_adjusted, parameter == "g")
bd_change <- filter(bd_delta, parameter == "g", reference == "Positive")
bd_case <- bd_log[pos_worst$id, ]
bd_trial <- filter(bd_stops, id == pos_worst$id, start == pos_worst$start)
stopifnot(nrow(bd_trial) == 1, bd_trial$g == 10, bd_trial$code == 0, bd_case$ordinary_passes == 0,
          bd_case$selected == "Corrected", bd_case$id %in% bd_checks$id,
          bd_case$id %in% intersect(bd_common, bd_fixed), all(bd_matched$n == length(bd_common)),
          all(bd_adjusted$n == length(bd_fixed)), bd_control$g[bd_case$id] == pos_worst$g)
# The diagnostic excludes the previously identified case only in its second row.
bd_others <- setdiff(bd_fixed, bd_case$id)
bd_sensitivity <- bind_rows(lapply(list(bd_fixed, bd_others), function(ids) {
  data.frame(n = length(ids), free = sqrt(mean((bd_control$g[ids] - 15)^2)),
             bounded = sqrt(mean((bd_log$g[ids] - 15)^2)))
}))
stopifnot(abs(bd_sensitivity$free[1] - bd_same_pair$rmse[1]) < 1e-9,
          abs(bd_sensitivity$bounded[1] - bd_same_pair$rmse[2]) < 1e-9)
for (i in which(bd_stats$method == "Bounded")) {
  row <- bd_stats[i, ]
  ids <- switch(row$sample, Matched = bd_common, SameStart = bd_fixed, Accepted = bd_ok$id)
  err <- bd_log[[row$parameter]][ids] - row$target
  hit <- abs(err) <= qnorm(.975) * bd_log[[paste0("se_", row$parameter)]][ids]
  stopifnot(length(ids) == row$n, abs(mean(err) - row$bias) < 1e-9,
            abs(sqrt(mean(err^2)) - row$rmse) < 1e-9,
            sum(hit) == row$covered, abs(mean(hit) - row$coverage) < 1e-9)
}
