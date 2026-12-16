# Separate RTMB tape and published-data comparisons, excluded from fit timings.
options(warn = 2, digits = 16)
args <- commandArgs(trailingOnly = TRUE)
probe_dir <- normalizePath(args[1], mustWork = TRUE)
page <- if (length(args) > 1L) {
  args[2]
} else {
  file.path(dirname(probe_dir), "fisheries-rust", "pollock-bridge")
}
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
)))
source(file.path(probe_dir, "fit-pm-blocks.R"))
# Pinned to the three files served by the public page on 2026-12-16.
manifest <- read.table(
  file.path(here, "page-sha256.txt"),
  col.names = c("sha256", "file"),
  stringsAsFactors = FALSE
)
stopifnot(identical(
  as.character(tools::sha256sum(file.path(page, manifest$file))),
  manifest$sha256
))
read_local <- function(name) read.csv(file.path(here, name))
t <- read_local("timing.csv")
err <- read_local("comparison.csv")
starts <- pm_blocks_inputs()
archive <- readRDS(file.path(probe_dir, "results", "pm-blocks.rds"))
baseline <- archive$fits$Rust
j <- jsonlite::read_json(
  file.path(page, "blocks.json"),
  simplifyVector = TRUE
)$five
published <- subset(j$timings, engine == "Rust")
fixed <- subset(
  read.csv(file.path(page, "blocks-fixed.csv")),
  blocks == 5 & engine == "Rust"
)
annual <- subset(
  read.csv(file.path(page, "blocks-annual.csv")),
  blocks == 5 & engine == "Rust"
)
stopifnot(
  identical(starts$block_starts, as.integer(j$starts)),
  j$fixed == 427,
  j$random == 120,
  abs(baseline$fit$objective - published$nll[1]) < 1e-8,
  max(abs(baseline$fit$par - fixed$estimate)) < 1e-9,
  max(abs(baseline$output$fixed_se - fixed$se)) < 1e-9,
  identical(names(baseline$fit$par), fixed$parameter),
  nrow(t) == 8L,
  all(table(t$pair, t$method) == 1L),
  all(table(t$position, t$method) == 2L),
  all(t$code == 0L),
  min(t$raw_min_eigen, t$min_eigen, t$inner_pivot) > 0,
  max(t$inner_score) < 1e-4,
  max(t$max_grad) < 1e-6,
  nrow(t) == nrow(err),
  max(err$nll) < 1e-6,
  max(err$fixed, err$mode, err$gradient) < 1e-4,
  max(abs(as.matrix(err[grepl("relative", names(err))]))) < 1e-6
)
checks <- lapply(c("FMM", "nlminb"), function(method) {
  run <- readRDS(file.path(here, paste0(method, ".rds")))
  a <- run$fit
  b <- run$output
  stopifnot(
    identical(run$start, baseline$start),
    all(run$checks$passed),
    identical(annual$year, b$recruitment$year)
  )
  annual_err <- max(abs(
    c(
      b$fishing$estimate / annual$mean_F_per_year,
      b$recruitment$estimate / annual$recruitment_millions,
      b$fishing$se / annual$mean_F_se_per_year,
      b$recruitment$se / annual$recruitment_se_millions
    ) -
      1
  ))
  # Use the original, independent RTMB Laplace engine to reevaluate both stops.
  ref <- pm_centered_model(starts)
  ref$env$inner.control$tol <- 1e-11
  stopifnot(identical(run$initial_joint, ref$env$par), annual_err < 1e-6)
  do.call(
    rbind,
    lapply(c("raw", "refined"), function(stage) {
      state <- if (stage == "raw") a$raw else a
      x <- state$par
      nll <- ref$fn(x)
      gr <- ref$gr(x)
      discrepancy <- max(abs(gr - state$gradient))
      stopifnot(abs(nll - state$objective) < 1e-7, discrepancy < 1e-6)
      if (stage == "refined") {
        stopifnot(max(abs(gr)) < 1e-6)
      }
      data.frame(
        method,
        stage,
        RTMB_nll = nll,
        RTMB_max_grad = max(abs(gr)),
        nll_difference = abs(nll - state$objective),
        max_gradient_difference = discrepancy,
        annual_relative_error = if (stage == "raw") NA_real_ else annual_err
      )
    })
  )
})
verification <- do.call(rbind, checks)
print(verification)
write.csv(verification, file.path(here, "verification.csv"), row.names = FALSE)
summary <- aggregate(
  cbind(
    solver,
    polish,
    optimize,
    hessian,
    total,
    raw_max_grad,
    max_grad,
    min_eigen
  ) ~ method,
  t,
  median
)
print(summary)
write.csv(summary, file.path(here, "medians.csv"), row.names = FALSE)
