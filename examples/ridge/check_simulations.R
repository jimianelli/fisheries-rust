# Independent checks for the simulated data and the fitted likelihood interface.
options(warn = 2)
source("reference.R")
source("backend.R")
ref_truth <- truth
source("simulation_fit.R")
stopifnot(identical(ref_truth, truth))
log <- read.csv("results/sim-fits.csv")
records <- subset(log, method == "Ordinary")
P <- vapply(1:4, function(a) exp(-a) * dnorm(1:100, 15*a, 4*a), numeric(100))
stopifnot(nrow(records) == 1000, identical(records$id, 1:1000))
check <- vapply(1:1000, function(i) {
  d <- simulate_fish(records$seed[i])
  f <- P %*% exp(d$logw)
  stopifnot(identical(digest::digest(as.integer(d$counts), algo = "sha256"), records$hash[i]),
            sum(d$counts) == records$fish[i], sum(d$counts > 0) == records$occupied[i])
  c(expected = sum(f), count = sum(d$counts), sumw = sum(d$logw), sumsq = sum(d$logw^2))
}, numeric(4))
residual <- (check["count", ] - check["expected", ])/sqrt(check["expected", ])
mw <- sum(check["sumw", ]) / 4e5
sw <- sqrt((sum(check["sumsq", ]) - 4e5 * mw^2)/(4e5 - 1))
print(c(mean_logw = mw, sd_logw = sw, fish = sum(check["count", ]),
        expected_fish = sum(check["expected", ]), residual_mean = mean(residual),
        residual_sd = sd(residual)))
stopifnot(abs(mw-2) < 0.02, abs(sw-2) < 0.02, abs(mean(residual)) < 0.15,
          abs(sd(residual)-1) < 0.15)
# Cross-check the objective, derivatives and random effects at the generating
# vector. RTMB receives the actual simulated data, independent of the Rust likelihood.
checks <- list()
for (id in c(1L, 2L, 132L, 894L)) {
  observed$N <- simulate_fish(260000L + id)$counts
  for (rc in c(FALSE, TRUE)) {
    rtmb <- rtmb_model(rc, inner.control = list(tol = 1e-11, step.tol = 1e-14,
                                               tol10 = 0, maxit = 150))
    rust <- rust_model(rc, observed$N)
    nll_gap <- abs(as.numeric(rtmb$fn(truth)) - rust$fn(truth))
    gradient_gap <- max(abs(rtmb$gr(truth) - rust$gr(truth)))
    mode_gap <- max(abs(rtmb$env$last.par.best[rtmb$env$random] - rust$mode()))
    checks[[length(checks) + 1L]] <- data.frame(id, corrected = rc, nll_gap, gradient_gap, mode_gap)
  }
}
checks <- do.call(rbind, checks)
print(checks)
stopifnot(all(checks$nll_gap < 1e-7), all(checks$gradient_gap < 1e-6), all(checks$mode_gap < 1e-7))
write.csv(checks, "results/sim-checks.csv", row.names = FALSE)
