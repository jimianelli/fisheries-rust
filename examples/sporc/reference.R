# Compare the actual vignette's RTMB graph with the native kernel in one process.
options(warn = 2)
.libPaths(c(normalizePath("library"), .libPaths()))
suppressPackageStartupMessages(library(SPoRC))
source("backend.R")
x <- readRDS("results/inputs.rds")
fit <- readRDS("results/fit.rds")
if (nzchar(Sys.getenv("SPORC_PROFILE"))) Rprof("results/setup.prof", interval = 0.5)
cat("Recording SPoRC 1.1.1 on RTMB", as.character(packageVersion("RTMB")), "\n")
build <- system.time(obj <- RTMB::MakeADFun(
  SPoRC:::cmb(SPoRC:::SPoRC_rtmb, x$data), x$par, map = x$map, random = NULL, silent = TRUE
))[["elapsed"]]
if (nzchar(Sys.getenv("SPORC_PROFILE"))) Rprof(NULL)
cat("Graph ready in", build, "seconds\n")
stopifnot(identical(names(obj$par), names(start)), max(abs(obj$par - start)) < 1e-13)
compare <- function(p) {
  native <- evaluate(p)
  a <- obj$fn(p)
  b <- as.numeric(obj$gr(p))
  c(rtmb = a, rust = native$f, nll_gap = abs(a - native$f),
    gradient_gap = max(abs(b - native$g)), rtmb_max_gradient = max(abs(b)))
}
points <- list(start = start, perturbed = fit$p + 0.01*cos(seq_len(n)), fit = fit$p)
checks <- do.call(rbind, lapply(points, compare))
print(checks, digits = 12)
saveRDS(checks, "results/comparison.rds")
stopifnot(all(is.finite(checks)), max(checks[, "nll_gap"]) < 1e-5,
          max(checks[, "gradient_gap"]) < 1e-4, checks["fit","rtmb_max_gradient"] < 1e-4)
source("benchmark.R")
