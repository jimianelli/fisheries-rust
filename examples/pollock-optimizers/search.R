# Start from exactly the bridge displacement. In the Laplace case use the
# bridge's initial profiled joint curvature for both coordinate transforms.
fit_solver <- function(
  obj,
  start,
  method,
  case,
  hessian,
  ref,
  mode = NULL,
  random = NULL,
  threads = 1L
) {
  is_re <- case == "recruitment"
  stopifnot(identical(start, ref$start))
  t0 <- tick()
  value <- obj$fn(start)
  anchor <- if (is_re) ref$fit$trace$value[1] else ref$anchor["start_nll"]
  stopifnot(abs(value - anchor) < 1e-7)
  L <- NULL
  if (is_re) {
    joint <- numeric(length(start) + length(random))
    joint[-random] <- start
    joint[random] <- mode(start)
    J <- hessian(joint)
    S <- J[-random, -random] -
      J[-random, random] %*%
        solve(J[random, random], J[random, -random])
    L <- chol(S)
  } else if (case == "scaled") {
    L <- chol(hessian(start))
  }
  decode <- if (is.null(L)) {
    identity
  } else {
    function(z) start + as.numeric(backsolve(L, z))
  }
  transform_gr <- if (is.null(L)) {
    as.numeric
  } else {
    function(g) as.numeric(backsolve(L, as.numeric(g), transpose = TRUE))
  }
  initial <- if (is.null(L)) start else numeric(length(start))
  nfn <- ngr <- 0L
  fn <- function(z) {
    nfn <<- nfn + 1L
    obj$fn(decode(z))
  }
  gr <- function(z) {
    ngr <<- ngr + 1L
    transform_gr(obj$gr(decode(z)))
  }
  budget <- list(iter.max = 1000L, eval.max = 1001L)
  t1 <- tick()
  fit <- switch(
    method,
    FMM = admb_fmm(initial, fn, gr, control = budget),
    nlminb = stats::nlminb(initial, fn, gr, control = budget),
    Newton = pm_optimize(list(fn = fn, gr = gr), hessian, initial)
  )
  t2 <- tick()
  theta <- decode(fit$par)
  v <- obj$fn(theta)
  g <- as.numeric(obj$gr(theta))
  stopifnot(is.finite(v), all(is.finite(g)), abs(v - fit$objective) < 1e-7)
  if (method == "Newton") {
    fit$convergence <- 0L
    fit$message <- "Bridge Newton gradient target"
    fit$evaluations <- c(nfn, ngr)
  }
  raw <- list(
    par = theta,
    objective = v,
    gradient = g,
    score = max(abs(g)),
    scaled = max(abs(transform_gr(g))),
    code = fit$convergence,
    message = fit$message,
    iterations = fit$iterations,
    fn = nfn,
    gr = ngr,
    reported = fit$evaluations
  )
  t3 <- tick()
  # Same Newton correction and acceptance test for both optimizers, only as
  # needed. Recompute final curvature independently for uncertainty.
  steps <- trials <- 0L
  raw$min_eigen <- NA_real_
  while (max(abs(g)) >= 1e-6 && steps < 5L) {
    H <- if (is_re) {
      obj$marginal_hessian(theta, method = "ad", threads = threads)
    } else {
      hessian(theta)
    }
    if (steps == 0L) {
      raw$min_eigen <- min(
        eigen(H, symmetric = TRUE, only.values = TRUE)$values
      )
    }
    R <- chol(H)
    step <- backsolve(R, backsolve(R, g, transpose = TRUE))
    alpha <- 1
    repeat {
      trial <- theta - alpha * step
      trial_value <- obj$fn(trial)
      trials <- trials + 1L
      if (
        is.finite(trial_value) &&
          trial_value <= v + 32 * .Machine$double.eps * max(1, abs(v))
      ) {
        break
      }
      alpha <- alpha / 2
      if (alpha < 2^-20) stop("Newton refinement line search stalled")
    }
    theta <- trial
    v <- trial_value
    g <- as.numeric(obj$gr(theta))
    steps <- steps + 1L
  }
  t4 <- tick()
  cat(sprintf(
    "%s/%s raw NLL %.11f, code %d, |g| %.4g, %d fn, %d gr, %.3f s, %d Newton steps to %.4g\n",
    case,
    method,
    raw$objective,
    raw$code,
    raw$score,
    nfn,
    ngr,
    t2 - t1,
    steps,
    max(abs(g))
  ))
  stopifnot(max(abs(g)) < 1e-6)
  list(
    par = theta,
    objective = v,
    gradient = g,
    iterations = fit$iterations,
    raw = raw,
    steps = steps,
    polish_calls = trials,
    start_nll = value,
    times = c(
      scale = t1 - t0,
      solver = t2 - t1,
      raw_check = t3 - t2,
      polish = t4 - t3
    )
  )
}
