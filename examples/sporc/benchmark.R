# Called by reference.R after the RTMB graph is ready.
elapsed <- function() unname(proc.time()[["elapsed"]])
native <- function(p) evaluate(p)
taped <- function(p) list(f = obj$fn(p), g = as.vector(obj$gr(p)))
engines <- list(Rust = native, RTMB = taped)
# Alternate order. Every call sees a fresh vector, so a last-value cache
# cannot substitute for either a forward or a reverse sweep.
batch <- 10L
warm <- do.call(rbind, lapply(1:8, function(run) {
  pts <- lapply(seq_len(batch), function(j) fit$p + 1e-4 * cos(seq_len(n) * (j + batch * run)))
  order <- if (run %% 2 == 1L) names(engines) else rev(names(engines))
  times <- sapply(order, function(k) {
    fn <- engines[[k]]
    invisible(fn(points$perturbed))
    t0 <- elapsed()
    for (p in pts) z <- fn(p)
    dt <- elapsed() - t0
    stopifnot(is.finite(z$f), all(is.finite(z$g)))
    dt * 1000 / batch
  })
  data.frame(run, engine = order, calls = batch, ms = unname(times))
}))
print(warm)
saveRDS(list(build = build, warm = warm, checks = checks), "results/speed.rds")
workers <- as.integer(Sys.getenv("SPORC_THREADS", "8"))
stopifnot(workers == fit$threads, workers >= 1, workers <= 16)
rtmb_hessian <- function(p, step = 1e-5) {
  # Each fork has an independent copy of the RTMB graph. Run from Rscript.
  columns <- parallel::mclapply(seq_len(n), function(k) {
    a <- b <- p
    a[k] <- p[k] + step
    b[k] <- p[k] - step
    (as.vector(obj$gr(a)) - as.vector(obj$gr(b))) / (2 * step)
  }, mc.cores = workers, mc.set.seed = FALSE)
  H <- do.call(cbind, columns)
  stopifnot(identical(dim(H), c(n,n)), all(is.finite(H)))
  list(H = (H + t(H))/2, asym = max(abs(H - t(H))))
}
# Start both optimizers from the vignette parameters. Newton corrections and
# the final covariance matrix use the same difference step in both engines.
cat("Starting RTMB optimization\n")
fn <- local({
  count <- 0L
  function(p) {
    count <<- count + 1L
    a <- obj$fn(p)
    if (count %% 500L == 0L) cat(count, "evaluations", elapsed()-t0, "seconds, NLL", a, "\n")
    a
  }
})
t0 <- elapsed()
res <- nlminb(start, fn, obj$gr,
              control = list(iter.max = 100000, eval.max = 100000, rel.tol = 1e-15))
optim_s <- elapsed() - t0
p <- res$par
v <- taped(p)
print(res[-1], digits = 14)
print(c(seconds = optim_s, max_gradient = max(abs(v$g))))
saveRDS(res, "results/rtmb-nlminb.rds")
t1 <- elapsed()
for (i in 0:5) {
  h <- rtmb_hessian(p)
  U <- chol(h$H)
  cat("RTMB Newton step", i, "seconds", elapsed() - t1, "NLL", format(v$f, digits=15),
      "max gradient", max(abs(v$g)), "Hessian asymmetry", h$asym, "minimum Cholesky pivot", min(diag(U)), "\n")
  if (max(abs(v$g)) < 1e-6 || i == 5) break
  candidate <- p - backsolve(U, forwardsolve(t(U), v$g))
  next_v <- taped(candidate)
  stopifnot(next_v$f <= v$f + 1e-7, max(abs(next_v$g)) < max(abs(v$g)))
  p <- candidate
  v <- next_v
}
se <- sqrt(diag(chol2inv(U)))
uncertainty_s <- elapsed() - t1
total <- elapsed() - t0
ref <- list(p = p, v = v, se = se, H = h$H, asym = h$asym,
            pivot = min(diag(U)), newton = i, optim_s = optim_s, uncertainty_s = uncertainty_s,
            elapsed = total, nlminb = res[-1], threads = workers)
saveRDS(ref, "results/rtmb-fit.rds")
cat("RTMB fit incl. covariance", total, "seconds\n")
stopifnot(max(abs(v$g)) < 1e-4, h$asym < 1e-3, all(is.finite(se)), all(se > 0))
report <- obj$report(p)
saveRDS(report, "results/rtmb-report.rds")
print(c(objective_gap = abs(v$f-fit$v$f), ssb_gap = max(abs(report$SSB-fit$v$ssb)),
        rec_gap = max(abs(report$Rec-fit$v$rec)), H_gap = max(abs(h$H-fit$H))))
