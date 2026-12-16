# Cross-check raw fits against the exact page data and summarize matched pairs.
options(warn = 2)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
probe <- normalizePath(commandArgs(trailingOnly = TRUE)[1], mustWork = TRUE)
site <- file.path(probe, "..", "fisheries-rust", "pollock-bridge")
check_hashes <- function(dir, file) {
  h <- read.table(file, col.names = c("hash", "path"), stringsAsFactors = FALSE)
  stopifnot(identical(
    as.character(tools::sha256sum(file.path(dir, h$path))),
    h$hash
  ))
}
check_hashes(site, "results/site-sha256.txt")
check_hashes(probe, "results/inputs-sha256.txt")
published <- function(id) {
  jsonlite::read_json(
    file.path(site, paste0(id, ".json")),
    simplifyVector = TRUE
  )
}
fixed <- published("benchmark")
recruit <- published("recruitment")
blocks <- published("blocks")$five
stopifnot(
  fixed$parameters == 1205,
  recruit$fixed_parameters == 1144,
  recruit$random_effects == 61,
  blocks$fixed == 427,
  blocks$random == 120,
  identical(blocks$starts, c(1964L, 1980L, 1991L, 2000L, 2011L))
)
tests <- c("fixed", "rtmb", "scaled", "recruitment", "blocks")
all_rows <- function(file) {
  tab <- lapply(tests, function(id) {
    path <- if (id == "blocks") {
      paste0("blocks/", file, ".csv")
    } else {
      paste0("results/", id, "-", file, ".csv")
    }
    read.csv(path, check.names = FALSE) |> mutate(case = id, .before = 1)
  })
  bind_rows(tab)
}
timings <- all_rows("timing")
errors <- all_rows("comparison")
derived <- all_rows("derived")
nll_ref <- c(
  fixed = fixed$refits$nll[1],
  rtmb = fixed$refits$nll[1],
  scaled = fixed$refits$nll[1],
  recruitment = recruit$refits$nll[1],
  blocks = blocks$timings$nll[1]
)
arch <- read.csv("results/archive.csv")
stopifnot(
  nrow(arch) == 26,
  max(arch$max_percent) < .0006,
  max(abs(arch$max_percent - unlist(fixed$archived_errors_pct)[arch$field])) <
    1e-6
)
stopifnot(
  all(abs(timings$nll - nll_ref[timings$case]) < 1e-7),
  all(timings$max_grad < 1e-6),
  all(timings$min_eigen > 0),
  all(timings$raw_min_eigen > 0),
  all(timings$solver > 0),
  all(timings$optimize >= timings$solver - 0.002),
  all(timings$total > timings$optimize),
  all(timings$fn >= timings$gr),
  all(errors$nll < 1e-7),
  all(errors$fixed < 1e-5),
  all(errors$fixed_se_relative < 1e-5),
  all(errors$derived_relative < 1e-6),
  all(derived$se > 0),
  nrow(timings) == 44L,
  nrow(errors) == 44L
)
for (id in tests) {
  d <- filter(timings, case == id)
  paired <- filter(d, method != "Newton") |>
    group_by(pair) |>
    summarise(
      first = method[which.min(position)],
      matches = n() == 2 && n_distinct(method) == 2,
      same_start = diff(range(start_nll)) < 1e-9
    )
  stopifnot(
    nrow(paired) == 4,
    sum(paired$first == "FMM") == 2,
    all(paired$matches),
    all(paired$same_start)
  )
  if (id %in% c("blocks", "recruitment")) {
    stopifnot(all(d$inner_score < 1e-4))
  }
  published_fit <- switch(id, blocks = blocks, recruitment = recruit, fixed)
  z <- filter(derived, case == id)
  pub <- filter(published_fit$estimates, engine == "Rust")
  ix <- match(z$term, pub$quantity)
  stopifnot(
    !anyNA(ix),
    max(abs(z$estimate / pub$estimate[ix] - 1)) < 1e-6,
    max(abs(z$se / pub$se[ix] - 1)) < 1e-6
  )
}
summary <- timings |>
  group_by(case, method) |>
  summarise(
    replicates = n(),
    solver = median(solver),
    optimize = median(optimize),
    polish = median(polish),
    fastest = min(total),
    slowest = max(total),
    total = median(total),
    calls = median(fn),
    gradients = median(gr),
    steps = median(steps),
    raw_code = max(code),
    raw_max_grad = max(raw_max_grad),
    raw_min_eigen = min(raw_min_eigen),
    max_grad = max(max_grad),
    min_eigen = min(min_eigen),
    nll = median(nll),
    .groups = "drop"
  )
paired <- timings |>
  filter(method != "Newton") |>
  select(case, pair, method, solver, optimize, total) |>
  pivot_wider(names_from = method, values_from = c(solver, optimize, total)) |>
  mutate(
    solver_ratio = solver_FMM / solver_nlminb,
    fit_ratio = total_FMM / total_nlminb,
    target_ratio = optimize_FMM / optimize_nlminb
  )
stopifnot(nrow(paired) == 20L)
for (item in c("timings", "summary", "paired", "errors", "derived")) {
  write.csv(
    get(item),
    file.path("results", paste0(item, ".csv")),
    row.names = FALSE
  )
}
print(summary, width = Inf)
print(
  paired |>
    group_by(case) |>
    summarise(
      faster = sum(fit_ratio < 1),
      median_pair = median(fit_ratio),
      low = min(fit_ratio),
      high = max(fit_ratio)
    )
)
cat("All reference checks passed.\n")

# Outside timing, independently re-record the original R model and check
# every saved solution and pre-correction stop, with no Rust evaluation.
source(file.path(probe, "fit-pm-laplace.R"))
data_in <- pm_inputs()
check_state <- function(id, method) {
  run <- readRDS(file.path("results", paste0(id, "-", method, ".rds")))
  is_re <- id == "recruitment"
  ref <- if (is_re) pm_recruitment_model(data_in) else pm_tape(data_in, "nll")
  if (is_re) {
    ref$env$inner.control$tol <- 1e-11
  }
  start <- ref$par + .005 * sin(seq_along(ref$par))
  start[names(start) == "log_q_ats"] <- start[names(start) == "log_q_ats"] + .05
  stopifnot(identical(start, run$start))
  do.call(
    rbind,
    lapply(c("raw", "refined"), function(stage) {
      state <- if (stage == "raw") run$fit$raw else run$fit
      x <- state$par
      nll <- ref$fn(x)
      gr <- as.numeric(ref$gr(x))
      error <- max(abs(gr - as.numeric(state$gradient)))
      if (stage == "refined") {
        stopifnot(max(abs(gr)) < 1e-6)
      }
      stopifnot(abs(nll - state$objective) < 1e-7, error < 1e-6)
      data.frame(
        case = id,
        method,
        stage,
        RTMB_nll = as.numeric(nll),
        RTMB_max_grad = max(abs(gr)),
        nll_difference = abs(nll - state$objective),
        max_gradient_difference = error
      )
    })
  )
}
checks <- bind_rows(
  lapply(setdiff(tests, "blocks"), function(id) {
    bind_rows(lapply(
      if (id == "fixed") c("FMM", "nlminb", "Newton") else c("FMM", "nlminb"),
      \(k) check_state(id, k)
    ))
  }),
  read.csv("blocks/verification.csv") |> mutate(case = "blocks")
)
stopifnot(
  nrow(checks) == 22L,
  max(checks$RTMB_max_grad[checks$stage == "refined"]) < 1e-6,
  max(checks$nll_difference) < 1e-7,
  max(checks$max_gradient_difference) < 1e-6
)
write.csv(checks, "results/rtmb-check.csv", row.names = FALSE)
print(checks)
cat("Fresh RTMB evaluations passed.\n")
