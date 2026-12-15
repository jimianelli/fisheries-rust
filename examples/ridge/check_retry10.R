# Recheck every ordinary retry with optimizer code zero under RTMB at the
# same conditional modes. Compare gradients even if the fit was rejected.
options(warn = 2)
source("reference.R")
source("backend.R")
source("simulation_fit.R")
source("fit.R")
source("multistart_config.R")
stopifnot(bounded)
rows <- subset(readRDS("build/retry10.rds"), code == 0L)
check_retry <- function(i) {
  row <- rows[i, ]
  observed$N <<- simulate_fish(row$seed)$counts
  stopifnot(identical(digest::digest(as.integer(observed$N), algo = "sha256"), row$hash))
  init <- setNames(unlist(row[paste0("start_", names(truth))]), names(truth))
  replay <- fit_sample(observed$N, FALSE, init, retain_modes = TRUE,
                       min_z = min_z, g_bounds = g_bounds)
  p <- unlist(row[names(truth)])
  stopifnot(identical(replay$row$nll, row$nll), identical(replay$row$gradient, row$gradient),
            identical(unlist(replay$row[names(truth)]), p), length(replay$modes) == 400L)
  rtmb <- make_model("RTMB", FALSE)
  rtmb$env$last.par.best[rtmb$env$random] <- replay$modes
  nll <- as.numeric(rtmb$fn(p))
  gradient <- max(abs(rtmb$gr(p)))
  h <- hessian(rtmb, p)
  data.frame(id = row$id, code = row$code, passed = row$passed, nll_gap = abs(nll - row$nll),
             gradient = row$gradient, rtmb_gradient = gradient,
             min_eigen = row$min_eigen, rtmb_min_eigen = h$minimum,
             asymmetry = row$asymmetry, rtmb_asymmetry = h$asym)
}
checks <- do.call(rbind, lapply(seq_len(nrow(rows)), check_retry))
print(checks)
stopifnot(identical(checks$id, rows$id), all(checks$nll_gap < 1e-7),
          all(abs(checks$gradient - checks$rtmb_gradient) < 1e-6),
          all((checks$gradient < 1e-4) == (checks$rtmb_gradient < 1e-4)),
          all((checks$min_eigen > 0) == (checks$rtmb_min_eigen > 0)),
          all((checks$asymmetry < 1e-3) == (checks$rtmb_asymmetry < 1e-3)))
write.csv(checks, "results/retry10-checks.csv", row.names = FALSE)
