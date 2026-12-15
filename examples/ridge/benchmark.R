options(warn = 2)
source("reference.R")
source("backend.R")
source("fit.R")
source("toy.R")
dir.create("results", showWarnings = FALSE)
export <- function(df, file) write.csv(df, file.path("results", file), row.names = FALSE)
stopifnot(sum(counts) == 2658, sum(counts > 0) == 1093)
run_toy("results")

# Alternate order and discard one pair of warm-up fits per method.
engines <- c("RTMB", "Rust")
order_for <- function(i) if (i %% 2) engines else rev(engines)
rows <- list()
rounds <- 8L
for (rc in c(TRUE, FALSE)) {
  for (i in 0:rounds) {
    pair <- list()
    for (engine in order_for(i)) {
      invisible(gc())
      fit <- fit_one(engine, rc, i)
      if (i > 0) rows[[length(rows) + 1L]] <- fit$row
      pair[[engine]] <- fit
    }
    if (rc) {
      r <- pair$Rust
      tmb <- pair$RTMB
      stopifnot(max(abs(r$par - tmb$par)) < 1e-7,
                max(abs(r$modes - tmb$modes)) < 1e-6,
                abs(r$row$nll - tmb$row$nll) < 1e-7,
                max(abs(r$H - tmb$H)) < 1e-3,
                max(abs(r$se - tmb$se)) < 1e-6)
    }
  }
}
times <- do.call(rbind, rows)
export(times, "fits.csv")
print(aggregate(cbind(setup_s, optim_s, checked_s, total_s) ~ engine, median,
                data = subset(times, method == "Corrected")))
export(data.frame(parameter = names(truth), truth, rtmb = tmb$par, rust = r$par,
                  rtmb_se = tmb$se, rust_se = r$se), "parameters.csv")

# Use the independent RTMB joint graph to check both mode vectors. Inspect
# the actual inner Hessian, before the determinant correction, one haul at a time.
check_modes <- function(fit) {
  x <- c(fit$par, fit$modes)
  env <- tmb$obj$env
  mg <- max(abs(env$f(x, order = 1)[env$random]))
  H <- as.matrix(env$spHess(x, random = TRUE))
  blocks <- split(1:400, rep(1:100, each = 4))
  eig <- vapply(blocks, function(j)
    min(eigen(H[j, j], symmetric = TRUE, only.values = TRUE)$values), numeric(1))
  stopifnot(mg < 1e-8, min(eig) > 0)
  data.frame(engine = fit$row$engine, haul = 1:100, min_eigen = eig, max_gradient = mg)
}
export(rbind(check_modes(tmb), check_modes(r)), "modes.csv")

# Common points, away from the ordinary singular endpoint. Each method uses
# the same sequence of p values and its own saved best inner starting point.
eval_pair <- function(obj, p) c(as.numeric(obj$fn(p)), obj$gr(p))
batches <- checks <- list()
for (rc in c(TRUE, FALSE)) {
  method <- if (rc) "Corrected" else "Ordinary"
  objs <- setNames(lapply(engines, make_model, corrected = rc), engines)
  for (p in list(start, truth)) {
    vals <- vapply(objs, eval_pair, numeric(6), p = p)
    stopifnot(max(abs(vals[, 1] - vals[, 2])) < 1e-6)
  }
  for (i in seq_len(rounds)) {
    pts <- lapply(1:10, function(j) truth + 0.01 * cos((1:5) * (10 * (i - 1) + j)))
    values <- list()
    for (engine in order_for(i)) {
      obj <- objs[[engine]]
      tic <- clock()
      a <- vapply(pts, function(p) eval_pair(obj, p), numeric(6))
      ms <- 1000 * (clock() - tic) / length(pts)
      stopifnot(all(is.finite(a)), ms > 0)
      values[[engine]] <- a
      batches[[length(batches) + 1L]] <- data.frame(run = i, method, engine,
                                                   calls = length(pts), ms)
    }
    d <- abs(values$RTMB - values$Rust)
    checks[[length(checks) + 1L]] <- data.frame(
      method, run = i, point = 1:10, do.call(rbind, pts),
      rtmb = values$RTMB[1, ], rust = values$Rust[1, ],
      nll_gap = d[1, ], gradient_gap = apply(d[-1, ], 2, max))
  }
}
timings <- do.call(rbind, batches)
check <- do.call(rbind, checks)
print(aggregate(ms ~ engine + method, timings, median))
print(aggregate(cbind(nll_gap, gradient_gap) ~ method, check, max))
stopifnot(nrow(check) == 160, max(check$gradient_gap) < 1e-6, max(check$nll_gap) < 1e-7)
export(timings, "timings.csv")
export(check, "checks.csv")

# Numerical derivative cross-check from the same inner starting point.
fd <- function(obj, p, u, rc) {
  at <- function(x) obj$evaluate(x, TRUE, u)$out
  grad <- at(p)[2:6]
  numerical <- vapply(1:5, function(i) {
    h <- (1:5 == i) * 1e-5
    (at(p + h)[1] - at(p - h)[1]) / 2e-5
  }, numeric(1))
  data.frame(method = if (rc) "Corrected" else "Ordinary",
             parameter = names(truth), gradient = grad, numerical, gap = abs(numerical - grad))
}
diffs <- rbind(fd(r$obj, r$par, r$modes, TRUE),
               fd(rust_model(FALSE), start, double(400), FALSE))
print(diffs)
stopifnot(max(diffs$gap) < 1e-4)
export(diffs, "derivatives.csv")
meta <- list(date = as.character(Sys.Date()), R = R.version.string, platform = R.version$platform,
             RTMB = as.character(packageVersion("RTMB")), TMB = as.character(packageVersion("TMB")),
             compiler = readLines("build/compiler.txt"), cpu = Sys.getenv("RIDGE_CPU", "unspecified"),
             data_sha256 = digest::digest(as.integer(counts), algo = "sha256"),
             fish = sum(counts), occupied = sum(counts > 0), max_count = max(counts),
             mode_gap = max(abs(r$modes - tmb$modes)), hessian_gap = max(abs(r$H - tmb$H)))
jsonlite::write_json(meta, "results/metrics.json", auto_unbox = TRUE, pretty = TRUE, digits = NA)
print(meta)
