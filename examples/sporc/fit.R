source("backend.R")
# Match nlminb's callback interface while sharing one native sweep per point.
cached <- local({
  last <- result <- NULL
  function(p) {
    if (!identical(p, last)) {
      result <<- evaluate(p)
      last <<- p
    }
    result
  }
})
time <- function() unname(proc.time()[["elapsed"]])
t0 <- time()
res <- nlminb(start, function(p) cached(p)$f, function(p) cached(p)$g,
              control = list(iter.max = 100000, eval.max = 100000, rel.tol = 1e-15, trace = 0))
optim_s <- time() - t0
p <- res$par
v <- evaluate(p)
print(res[-1], digits = 15)
print(c(seconds = optim_s, max_gradient = max(abs(v$g))))
saveRDS(res,"results/nlminb.rds")
stopifnot(is.finite(v$f), all(is.finite(v$g)))
t1 <- time()
for (i in 0:5) {
  h <- hessian(p)
  U <- chol(h$H)
  cat("Newton step", i, "NLL", format(v$f,digits=15), "max gradient", max(abs(v$g)),
      "Hessian asymmetry", h$asym, "minimum Cholesky pivot", min(diag(U)), "\n")
  if (max(abs(v$g)) < 1e-6 || i == 5) break
  candidate <- p - backsolve(U, forwardsolve(t(U), v$g))
  next_v <- evaluate(candidate)
  stopifnot(next_v$f <= v$f + 1e-7, max(abs(next_v$g)) < max(abs(v$g)))
  p <- candidate
  v <- next_v
}
stopifnot(max(abs(v$g)) < 1e-4, h$asym < 1e-3)
se <- sqrt(diag(chol2inv(U)))
J <- h$J
sum_regions <- function(J) rowsum(J, rep(1:62, each = 5), reorder = FALSE)
D <- rbind(J, sum_regions(J[1:310,]), sum_regions(J[311:620,]))
report_se <- sqrt(colSums(forwardsolve(t(U), t(D))^2))
stopifnot(all(is.finite(report_se)), all(is.finite(se)), all(se > 0))
uncertainty_s <- time() - t1
elapsed <- time() - t0
fit <- list(p = p, v = v, se = se, report_se = report_se, H = h$H, asym = h$asym,
            pivot = min(diag(U)), newton = i, optim_s = optim_s, uncertainty_s = uncertainty_s,
            elapsed = elapsed, nlminb = res[-1], threads = as.integer(Sys.getenv("SPORC_THREADS","8")))
saveRDS(fit, "results/fit.rds")
print(c(optim_s = optim_s, uncertainty_s = uncertainty_s, elapsed = elapsed,
        ssb2021 = sum(tail(v$ssb, 5)), rec2021 = sum(tail(v$rec, 5))))
