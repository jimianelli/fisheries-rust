# Recheck every ordinary retry with optimizer code zero under RTMB at the
# same conditional modes. Compare gradients even if the fit was rejected.
options(warn = 2)
source("reference.R")
source("backend.R")
source("simulation_fit.R")
source("fit.R")
source("multistart_config.R")
stopifnot(bounded)
tag <- if (allretry) "allretry" else "retry10"
rows <- subset(readRDS(paste0("build/", tag, ".rds")), code == 0L)
if (allretry) {
  # Replay the haul sensitivity from its original ridge vector and exact
  # conditional modes. Verify the hexadecimal NLL before comparing with RTMB.
  haul <- read.csv("results/allretry-haul.csv", colClasses = c(nll_hex = "character", donor_nll_hex = "character"))
  haul <- subset(haul, code == 0L)
  haul$nll <- as.numeric(haul$nll_hex)
  rows <- rbind(rows, haul[names(rows)])
}
check_retry <- function(i) {
  row <- rows[i, ]
  observed$N <<- simulate_fish(row$seed)$counts
  stopifnot(identical(digest::digest(as.integer(observed$N), algo = "sha256"), row$hash))
  init <- setNames(unlist(row[paste0("start_", names(truth))]), names(truth))
  modes <- NULL
  if (row$mode_start_norm > 0) {
    rc <- fit_sample(observed$N, TRUE, starts[row$donor_start, ], retain_modes = TRUE,
                     min_z = min_z, g_bounds = g_bounds)
    stopifnot(rc$row$passed, identical(sprintf("%a", rc$row$nll), row$donor_nll_hex),
              max(abs(init - unlist(rc$row[names(truth)]))) < 1e-12)
    init <- unlist(rc$row[names(truth)])
    modes <- rc$modes
  }
  replay <- fit_sample(observed$N, FALSE, init, initial_modes = modes, retain_modes = TRUE,
                       min_z = min_z, g_bounds = g_bounds)
  p <- unlist(replay$row[names(truth)])
  stopifnot(identical(replay$row$nll, row$nll), abs(replay$row$gradient - row$gradient) < 1e-10,
            max(abs(p - unlist(row[names(truth)]))) < 1e-12, length(replay$modes) == 400L,
            identical(row$passed, replay$row$passed))
  rtmb <- make_model("RTMB", FALSE)
  rtmb$env$last.par.best[rtmb$env$random] <- replay$modes
  nll <- as.numeric(rtmb$fn(p))
  gradient <- max(abs(rtmb$gr(p)))
  h <- hessian(rtmb, p)
  out <- data.frame(id = row$id, code = row$code, passed = row$passed, nll_gap = abs(nll - row$nll),
             gradient = row$gradient, rtmb_gradient = gradient,
             min_eigen = row$min_eigen, rtmb_min_eigen = h$minimum,
             asymmetry = row$asymmetry, rtmb_asymmetry = h$asym)
  if (allretry) {
    out$initialization <- if (is.null(modes)) "Fixed" else "Haul"
    out$se_gap <- if (row$passed) {
      se <- sqrt(diag(chol2inv(chol(h$H))))
      max(abs(se - unlist(row[paste0("se_", names(truth))])))
    } else NA_real_
  }
  out
}
checks <- do.call(rbind, lapply(seq_len(nrow(rows)), check_retry))
if (allretry) {
  checks <- cbind(rows[c("donor_start", "donor_rank")], checks)
  stopifnot(all(checks$se_gap[checks$passed] < 1e-5))
}
print(checks)
stopifnot(identical(checks$id, rows$id), all(checks$nll_gap < 1e-7),
          all(abs(checks$gradient - checks$rtmb_gradient) < 1e-6),
          all((checks$gradient < 1e-4) == (checks$rtmb_gradient < 1e-4)),
          all((checks$min_eigen > 0) == (checks$rtmb_min_eigen > 0)),
          all((checks$asymmetry < 1e-3) == (checks$rtmb_asymmetry < 1e-3)))
write.csv(checks, paste0("results/", tag, "-checks.csv"), row.names = FALSE)
