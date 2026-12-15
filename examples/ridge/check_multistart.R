# At the four largest squared growth errors, evaluate the selected parameters
# in RTMB independently. The same ordinary or corrected objective is used
# as in the selected fit. This is a diagnostic and never changes the selection.
options(warn = 2)
source("reference.R")
source("backend.R")
source("simulation_fit.R")
source("fit.R")
source("multistart_config.R")
decisions <- read.csv(result("fits"))
worst <- function(d) head(order(abs(d$g - truth[["g"]]), decreasing = TRUE, na.last = NA), 4)
extremes <- worst(decisions)
if (ridge10) {
  previous <- read.csv("results/bounded-fits.csv")
  rescued <- which(decisions$passed & !previous$passed)
  extremes <- unique(c(worst(previous), extremes, rescued, 427L))
  stopifnot(all(decisions$passed[extremes]))
} else if (positive) {
  previous <- if (bounded) "results/positive-fits.csv" else "results/multistart-fits.csv"
  extremes <- union(worst(read.csv(previous)), extremes)
  extremes <- extremes[decisions$passed[extremes]]
}
reference <- readRDS("build/sim-fits.rds")
attempts <- readRDS(paste0("build/", prefix, ".rds"))
if (ridge10) {
  # The ordinary winners still come from the ten bounded ordinary starts.
  attempts <- rbind(subset(readRDS("build/bounded.rds"), method == "Ordinary"), attempts)
}
checks <- list()
for (i in extremes) {
  row <- decisions[i, ]
  observed$N <- simulate_fish(row$seed)$counts
  rc <- row$selected == "Corrected"
  fit <- if (ridge10) subset(attempts, id == i & method == row$selected & nll_rank == 1L) else
    if (rc && positive) subset(attempts, id == i & method == "Corrected") else
    if (rc) subset(reference, id == i & method == "Corrected" & start_factor == 1.4) else
    subset(attempts, id == i & nll_rank == 1)
  stopifnot(nrow(fit) == 1, fit$passed, fit$hash == row$hash,
            identical(row$hash, digest::digest(as.integer(observed$N), algo = "sha256")))
  p <- unlist(fit[names(truth)], use.names = TRUE)
  rust <- rust_model(rc, observed$N)
  rtmb <- make_model("RTMB", rc)
  if (positive) {
    # Recover the selected inner mode. Starting from zero at the final fixed
    # effects can lead to a different local mode than the original fit.
    replay <- fit_sample(observed$N, rc, starts[fit$start, ], retain_modes = TRUE,
                         min_z = mortality_floor, g_bounds = g_bounds)
    stopifnot(replay$row$passed, identical(replay$row$nll, fit$nll),
              identical(unlist(replay$row[names(truth)]), p), p[["z"]] > mortality_floor,
              p[["g"]] > g_bounds[1], p[["g"]] < g_bounds[2])
    rust$reset(replay$modes)
    rtmb$env$last.par.best[rtmb$env$random] <- replay$modes
  }
  value <- as.numeric(rtmb$fn(p))
  g <- as.numeric(rtmb$gr(p))
  z <- rust$evaluate(p, TRUE)
  h <- hessian(rtmb, p)
  se <- sqrt(diag(chol2inv(chol(h$H))))
  checks[[length(checks)+1]] <- data.frame(
    id = i, selected = row$selected, nll = value, max_gradient = max(abs(g)),
    min_eigen = h$minimum, asymmetry = h$asym,
    nll_gap = max(abs(value - c(fit$nll, z$out[1]))),
    gradient_gap = max(abs(g - z$out[2:6])),
    score_norm_gap = abs(max(abs(g)) - fit$gradient),
    se_gap = max(abs(se - unlist(fit[paste0("se_", names(truth))]))))
}
checks <- do.call(rbind, checks)
print(checks)
stopifnot(nrow(checks) >= 4, identical(checks$id, extremes),
          all(checks$nll_gap < 1e-7), all(checks$gradient_gap < 1e-6),
          all(checks$score_norm_gap < 1e-6), all(checks$se_gap < 1e-5),
          all(checks$max_gradient < 1e-4), all(checks$min_eigen > 0), all(checks$asymmetry < 1e-3))
write.csv(checks, paste0("results/", prefix, "-checks.csv"), row.names = FALSE)
