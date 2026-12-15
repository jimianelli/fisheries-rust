# Adapted from K. Kristensen's RTMB ridge-correction vignette, b6a50132.
# The same simulation is used in all fits. Keep RTMB's ordering of logW.
library(RTMB)
stopifnot("ridge.correct" %in% names(formals(MakeADFun)))
mark <- get("Term", asNamespace("RTMB"))
parameters <- list(g = 15, z = 1, logsdrate = log(4), meanw = 2,
                   logsdw = log(2), logW = matrix(0, 4, 100))
truth <- unlist(parameters[1:5])
start <- truth * 1.4
observed <- list(N = matrix(0, 100, 100))
fish <- function(par) {
  getAll(observed, par)
  N <- OBS(N)
  prior <- -sum(dnorm(logW, meanw, exp(logsdw), log = TRUE))
  P <- AD(matrix(0, 100, 4))
  for (age in 1:4)
    P[, age] <- exp(-z * age) * dnorm(1:100, g * age, exp(logsdrate) * age)
  W <- exp(logW)
  F <- P %*% W
  REPORT(P)
  REPORT(W)
  REPORT(F)
  prior - sum(mark(dpois(N, F, log = TRUE)))
}

rtmb_model <- function(corrected, ...) {
  MakeADFun(fish, parameters, random = "logW", ridge.correct = corrected,
            silent = TRUE, ...)
}
set.seed(123)
counts <- observed$N <- rtmb_model(FALSE)$simulate()$N
stopifnot(identical(dim(counts), c(100L, 100L)), all(is.finite(counts)))
