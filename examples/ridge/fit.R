# Run each fit with a new object, identical data and the same outer optimizer.
make_model <- function(engine, corrected) {
  if (engine == "Rust") return(rust_model(corrected))
  rtmb_model(corrected, inner.control = list(tol = 1e-11, step.tol = 1e-14,
                                              tol10 = 0, maxit = 150))
}

hessian <- function(obj, p, step = 1e-6) {
  D <- vapply(1:5, function(i) {
    delta <- step * (1:5 == i)
    (obj$gr(p + delta) - obj$gr(p - delta)) / (2 * step)
  }, numeric(5))
  H <- (D + t(D)) / 2
  list(H = H, asym = max(abs(D - t(D))),
       minimum = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
}

clock <- function() as.numeric(Sys.time())
fit_one <- function(engine, corrected, run) {
  method <- if (corrected) "Corrected" else "Ordinary"
  t0 <- clock()
  obj <- make_model(engine, corrected)
  t1 <- clock()
  issues <- character()
  fit <- withCallingHandlers(nlminb(start, obj$fn, obj$gr), warning = function(w) {
    if (corrected || conditionMessage(w) != "NA/NaN function evaluation")
      stop(conditionMessage(w))
    issues <<- c(issues, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  t2 <- clock()
  p <- fit$par
  raw_grad <- max(abs(obj$gr(p)))
  if (corrected) {
    # Always include this step and a fresh Hessian in corrected fit times.
    stopifnot(fit$convergence == 0)
    initial <- hessian(obj, p)
    stopifnot(initial$minimum > 0, initial$asym < 1e-3)
    p <- p - drop(solve(initial$H, obj$gr(p)))
  }
  value <- as.numeric(obj$fn(p))
  score <- obj$gr(p)
  mg <- max(abs(score))
  if (corrected) {
    h <- hessian(obj, p)
    se <- sqrt(diag(chol2inv(chol(h$H))))
    stopifnot(mg < 1e-4, h$minimum > 0, h$asym < 1e-3,
              value <= fit$objective + 1e-7, all(is.finite(se)))
  } else {
    # The Hessian across a ridge is unstable. Record the attempted check
    # separately from the time to the unsuccessful optimizer stop.
    h <- tryCatch(hessian(obj, p), error = function(e) list(
      minimum = NA_real_, asym = NA_real_, error = conditionMessage(e)))
    se <- rep(NA_real_, 5)
  }
  t3 <- clock()
  if (engine == "Rust") {
    result <- obj$evaluate(p, TRUE)
    modes <- result$modes
    inner <- result$out[7]
  } else {
    obj$fn(p)
    x <- obj$env$last.par
    stopifnot(max(abs(x[-obj$env$random] - p)) < 1e-10)
    modes <- x[obj$env$random]
    inner <- max(abs(obj$env$f(x, order = 1)[obj$env$random]))
  }
  if (corrected) stopifnot(inner < 1e-8)
  row <- data.frame(run, engine, method, setup_s = t1 - t0, optim_s = t2 - t1,
                    checked_s = if (corrected) t3 - t1 else NA_real_,
                    total_s = if (corrected) t3 - t0 else NA_real_,
                    iterations = fit$iterations, fn_calls = fit$evaluations[[1]],
                    gr_calls = fit$evaluations[[2]], code = fit$convergence,
                    message = fit$message, warnings = length(issues),
                    initial_nll = fit$objective, initial_gradient = raw_grad,
                    nll = value, gradient = mg, inner_gradient = inner,
                    min_eigen = h$minimum, asymmetry = h$asym,
                    hessian_error = if (is.null(h$error)) "" else h$error,
                    as.list(p), row.names = NULL)
  cat(sprintf("%s %s %d   %.4fs optimizer, code %d, %d warnings, NLL %.10f, gradient %.3g, min eigenvalue %.5g\n",
              engine, method, run, row$optim_s, row$code, row$warnings, value, mg, h$minimum))
  list(row = row, obj = obj, par = p, se = se, modes = modes, H = h$H)
}
