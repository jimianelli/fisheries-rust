# Matched fits for the four-age example. The .C calls use only the Rust library.
truth <- c(g = 15, z = 1, logsdrate = log(4), meanw = 2, logsdw = log(2))
mortality_floor <- 1e-8
simulate_fish <- function(seed) {
  sim <- .C("ridge_simulate", as.double(truth), as.integer(seed),
            counts = double(10000), logw = double(400))
  stopifnot(all(is.finite(sim$logw)), all(is.finite(sim$counts)),
            all(sim$counts >= 0), all(sim$counts == floor(sim$counts)))
  list(counts = matrix(sim$counts, 100, 100), logw = matrix(sim$logw, 4, 100))
}

# Hold the mode used to initialize the ten perturbations fixed. Recompute
# the mode at each parameter vector, including on both sides of a ridge.
diagnose <- function(obj, p, init, lower, upper) {
  z <- obj$evaluate(p, TRUE, init)
  g <- z$out[2:6]
  # A bound stop lacks an interior two-sided interval. Keep its score for audit.
  if (any(p <= lower | p >= upper))
    return(list(p = p, nll = z$out[1], mg = max(abs(g)), inner = z$out[7],
                min_eigen = NA_real_, asym = NA_real_, se = rep(NA_real_, 5), valid = FALSE))
  H <- vapply(seq_along(p), function(j) {
    h <- min(1e-6, (p[j] - lower[j]) / 2, (upper[j] - p[j]) / 2)
    step <- (seq_along(p) == j) * h
    plus <- obj$evaluate(p + step, TRUE, z$modes)$out[2:6]
    minus <- obj$evaluate(p - step, TRUE, z$modes)$out[2:6]
    (plus - minus) / (2 * h)
  }, numeric(5))
  asym <- max(abs(H - t(H)))
  H <- (H + t(H)) / 2
  mineig <- if (all(is.finite(H))) min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) else NA_real_
  se <- rep(NA_real_, 5)
  if (is.finite(mineig) && mineig > 0)
    se <- tryCatch(sqrt(diag(chol2inv(chol(H)))), error = function(e) se)
  valid <- all(is.finite(c(z$out, mineig, asym, se))) && mineig > 0 &&
    asym < 1e-3 && all(se > 0) && z$out[7] < 1e-8
  list(p = p, nll = z$out[1], g = g, mg = max(abs(g)), inner = z$out[7],
       modes = z$modes, H = H, asym = asym, min_eigen = mineig, se = se, valid = valid)
}

fit_sample <- function(y, corrected, start, initial_modes = NULL, retain_modes = FALSE,
                       min_z = -Inf, g_bounds = c(-Inf, Inf)) {
  lower <- c(g_bounds[1], min_z, rep(-Inf, 3))
  upper <- c(g_bounds[2], rep(Inf, 4))
  stopifnot(identical(names(start), names(truth)), length(g_bounds) == 2L,
            all(lower < upper), all(start >= lower & start <= upper), start[["z"]] > min_z)
  obj <- rust_model(corrected, y)
  if (!is.null(initial_modes)) {
    stopifnot(length(initial_modes) == 400L, all(is.finite(initial_modes)))
    obj$reset(initial_modes)
  }
  method <- if (corrected) "Corrected" else "Ordinary"
  errors <- warnings <- character()
  raw <- last <- opt <- NULL
  steps <- 0L
  withCallingHandlers(tryCatch({
    opt <- nlminb(start, obj$fn, obj$gr, lower = lower, upper = upper)
    raw <- last <- diagnose(obj, opt$par, obj$mode(), lower, upper)
    # Apply the same guarded refinement to both methods. Never turn an
    # optimizer failure into a success by accepting a post hoc update.
    if (opt$convergence == 0L && abs(opt$objective - raw$nll) < 1e-6) {
      while (isTRUE(last$valid) && last$mg >= 1e-4 && steps < 3L) {
        p <- last$p - drop(solve(last$H, last$g))
        if (any(p <= lower | p >= upper)) break
        candidate <- diagnose(obj, p, last$modes, lower, upper)
        if (!candidate$valid || candidate$nll > last$nll + 1e-7 ||
            candidate$mg >= last$mg) break
        last <- candidate
        steps <- steps + 1L
      }
    }
  }, error = function(e) errors <<- conditionMessage(e)),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  reason <- if (length(errors)) "Numerical error" else if (last$p[["z"]] <= min_z) {
    "Mortality boundary"
  } else if (last$p[["g"]] <= lower[1] || last$p[["g"]] >= upper[1]) {
    "Growth boundary"
  } else if (opt$convergence != 0) {
    "Optimizer code"
  } else if (!all(is.finite(c(last$nll, last$mg, last$inner))) ||
             abs(raw$nll - opt$objective) >= 1e-6 || last$inner >= 1e-8) {
    "Objective or inner mode"
  } else if (last$mg >= 1e-4) "Gradient" else if (!last$valid) "Hessian or SE" else "Passed"
  # Retain the actual optimizer endpoint and all available checks on failures.
  empty <- truth * NA_real_
  if (is.null(opt)) opt <- list(par = empty, objective = NA_real_, convergence = NA_integer_,
                                message = "", iterations = NA_integer_)
  if (is.null(raw)) raw <- list(mg = NA_real_, nll = NA_real_)
  if (is.null(last)) last <- list(p = opt$par, nll = NA_real_, mg = NA_real_, inner = NA_real_,
                                  min_eigen = NA_real_, asym = NA_real_, se = empty)
  named <- function(x, prefix) as.list(setNames(x, paste0(prefix, names(truth))))
  row <- data.frame(method, code = opt$convergence, message = opt$message, iterations = opt$iterations,
             warnings = length(warnings), warning_text = paste(unique(warnings), collapse = " | "),
             error = paste(errors, collapse = " | "), optimizer_nll = opt$objective,
             initial_nll = raw$nll, initial_gradient = raw$mg, newton_steps = steps,
             nll = last$nll, gradient = last$mg, inner_gradient = last$inner,
             min_eigen = last$min_eigen, asymmetry = last$asym,
             passed = reason == "Passed", reason, named(opt$par, "initial_"),
             named(last$p, ""), named(last$se, "se_"), row.names = NULL)
  # The best cached mode can predate the last Newton refinement.
  if (retain_modes) list(row = row, modes = last$modes) else row
}

simulate_pair <- function(id) {
  seed <- 260000L + id
  d <- simulate_fish(seed)
  y <- d$counts
  hash <- digest::digest(as.integer(y), algo = "sha256")
  # The second start is a separate sensitivity on the same observations.
  # Neither a failed fit nor an extreme estimate triggers replacement.
  do.call(rbind, lapply(c(1.4, 1.1), function(scale) {
    p0 <- scale * truth
    data.frame(id, seed, hash, fish = sum(y), occupied = sum(y > 0),
               mean_logw = mean(d$logw), sd_logw = sd(d$logw), start_factor = scale,
               rbind(fit_sample(y, FALSE, p0), fit_sample(y, TRUE, p0)))
  }))
}
