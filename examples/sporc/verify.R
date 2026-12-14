# Independent checks against the archived five-region fit, separate from
# the fresh RTMB comparison. Never use archive estimates to start a fit.
source("backend.R")
fit <- readRDS("results/fit.rds")
src <- Sys.getenv("SPORC_SOURCE", if (dir.exists("upstream")) "upstream" else "../sporc-upstream")
dir <- file.path(src, "dev/dev_output/5_Region_Model_Sablefish")
old <- readRDS(file.path(dir, "sd_rep.RDS"))
rep <- readRDS(file.path(dir, "rep.RDS"))
stopifnot(identical(names(start), names(old$par.fixed)), isTRUE(old$pdHess))
at_old <- evaluate(old$par.fixed)
test <- c(component = max(abs(at_old$parts - vapply(rep[parts], sum, numeric(1)))),
          gradient = max(abs(at_old$g - old$gradient.fixed)),
          SSB = max(abs(at_old$ssb - rep$SSB)), Rec = max(abs(at_old$rec - rep$Rec)),
          movement = max(abs(at_old$movement - rep$Movement[,,1,c(1,7,16),1])),
          objective_refit = abs(fit$v$f - rep$jnLL),
          ssb_refit = max(abs(fit$v$ssb - rep$SSB)),
          rec_refit = max(abs(fit$v$rec - rep$Rec)))
print(test, digits = 8)
stopifnot(max(test[1:5]) < 1e-6, max(test[6:8]) < 1e-4, max(abs(fit$v$g)) < 1e-4,
          min(diag(chol(fit$H))) > 0, all(is.finite(fit$se)), all(fit$se > 0))
# Independently check the gradient by perturbing all mapped parameter groups.
p <- fit$p + 0.01 * sin(seq_len(n))
a <- evaluate(p)
directions <- lapply(1:4, function(j) cos(j * seq_len(n)) / sqrt(n))
gap <- vapply(directions, function(v) {
  delta <- 1e-4
  fd <- (evaluate(p+delta*v)$f - evaluate(p-delta*v)$f) / (2*delta)
  abs(fd - sum(a$g*v))
}, numeric(1))
print(gap)
stopifnot(max(gap) < 1e-4)
saveRDS(c(test, directional = max(gap)), "results/archive-check.rds")
