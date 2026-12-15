# Recreate the original fits in full precision. Never pass rounded CSV
# estimates or a corrected objective, Hessian or covariance into a refit.
options(warn = 2)
source("backend.R")
source("simulation_fit.R")
workers <- as.integer(Sys.getenv("RIDGE_WORKERS", "4"))
stopifnot(workers >= 1, workers <= 16)
baseline <- read.csv("results/sim-fits.csv")
stopifnot(nrow(baseline) == 2000L, all(baseline$start_factor == 1.4),
          all(table(baseline$id, baseline$method) == 1L),
          all(baseline$seed == 260000L + baseline$id))
baseline_rds <- readRDS("build/sim-fits.rds")
donors <- subset(baseline_rds, start_factor == 1.4 & method == "Corrected")
donors <- donors[order(donors$id), ]
stopifnot(identical(donors$id, 1:1000), length(unique(donors$hash)) == 1000)
stopifnot(identical(baseline$hash, rep(donors$hash, each = 2L)))

warm_pair <- function(i) {
  donor <- donors[i, ]
  y <- simulate_fish(donor$seed)$counts
  stopifnot(identical(digest::digest(as.integer(y), algo = "sha256"), donor$hash))
  # Recover the exact conditional modes at the final corrected estimates.
  rc <- fit_sample(y, TRUE, 1.4 * truth, retain_modes = TRUE)
  stopifnot(all(vapply(names(rc$row), function(k) identical(rc$row[[k]], donor[[k]]), logical(1))))
  p <- unlist(donor[names(truth)], use.names = TRUE)
  finite <- all(is.finite(p))
  source <- if (donor$passed) "Passed" else if (finite) "Finite endpoint" else "Fallback"
  if (finite) {
    stopifnot(length(rc$modes) == 400L, all(is.finite(rc$modes)))
    modes <- rc$modes
  } else {
    # One data set has no corrected vector. Retain its ordinary attempt.
    p <- 1.4 * truth
    modes <- double(400)
  }
  # Both inputs use exactly the same data, fixed effects and optimization.
  # A new ordinary objective solves the inner problem at every evaluation.
  fixed <- fit_sample(y, FALSE, p)
  full <- fit_sample(y, FALSE, p, initial_modes = modes)
  stopifnot(fixed$method == "Ordinary", full$method == "Ordinary")
  data.frame(id = i, seed = donor$seed, hash = donor$hash, source,
             strategy = c("Fixed", "Modes"),
             as.list(setNames(p, paste0("start_", names(p)))),
             mode_start_norm = c(0, sqrt(sum(modes^2))),
             rbind(fixed, full))
}
rows <- parallel::mclapply(1:1000, warm_pair, mc.cores = workers, mc.set.seed = FALSE)
stopifnot(all(vapply(rows, is.data.frame, logical(1))))
warm <- do.call(rbind, rows)
stopifnot(nrow(warm) == 2000L, all(table(warm$id, warm$strategy) == 1),
          all(table(warm$hash, warm$strategy) == 1))
saveRDS(warm, "build/warm-fits.rds")
write.csv(warm, "results/warm-fits.csv", row.names = FALSE)
print(with(warm, table(strategy, reason, source)))
print(with(warm, table(strategy, code, useNA = "ifany")))
print(with(warm, table(strategy, error)))
print(with(warm, table(strategy, warning_text)))
print(summary(subset(warm, passed, c(gradient, min_eigen, inner_gradient, asymmetry))))
print(subset(warm, id %in% c(132, 434, 894), c(id, source, strategy, code, passed, gradient, g, z, nll)))
