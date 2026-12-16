# Compare a new model from R. Supply a zero-argument function that creates a
# fresh list with par (or start), fn and gr, such as a TMB or RTMB object.
# The two fits use identical starting vectors and unbounded parameter scales.
# The timer excludes model creation and post-fit diagnostics.
evaluate_fmm <- function(
  make_model,
  repetitions = 5L,
  crit = 1e-4,
  hessian = TRUE,
  budget = list(iter.max = 1000L, eval.max = 1001L)
) {
  stopifnot(
    is.function(make_model),
    length(repetitions) == 1L,
    is.finite(repetitions),
    repetitions >= 1,
    repetitions == as.integer(repetitions),
    all(names(budget) %in% c("iter.max", "eval.max"))
  )
  origin <- make_model()
  start <- if (is.null(origin[["par"]])) origin[["start"]] else origin[["par"]]
  stopifnot(length(start) > 0, is.numeric(start), all(is.finite(start)))
  f0 <- as.numeric(origin$fn(start))
  g0 <- as.numeric(origin$gr(start))
  stopifnot(
    length(f0) == 1L,
    length(g0) == length(start),
    all(is.finite(c(f0, g0)))
  )
  solvers <- list(
    fmm = \(obj) {
      admbfmm::admb_fmm(
        start,
        obj$fn,
        obj$gr,
        control = c(budget, list(crit = crit))
      )
    },
    nlminb = \(obj) stats::nlminb(start, obj$fn, obj$gr, control = budget)
  )
  results <- list()
  times <- matrix(
    NA_real_,
    repetitions,
    2L,
    dimnames = list(NULL, names(solvers))
  )
  for (i in 0:repetitions) {
    order <- if (i %% 2L) names(solvers) else rev(names(solvers))
    for (method in order) {
      obj <- make_model()
      fit <- solvers[[method]]
      begin <- Sys.time()
      out <- fit(obj)
      ms <- as.numeric(difftime(Sys.time(), begin, units = "secs")) * 1000
      if (i == 0L) {
        results[[method]] <- out
      } else {
        if (
          !identical(out$convergence, results[[method]]$convergence) ||
            !isTRUE(all.equal(out$par, results[[method]]$par, tolerance = 1e-7))
        ) {
          stop(
            "Repeated fits differ. Check model initialization and random seeds."
          )
        }
        times[i, method] <- ms
      }
    }
  }
  summary <- do.call(
    rbind,
    lapply(names(solvers), function(method) {
      model <- make_model()
      stopifnot(
        isTRUE(all.equal(as.numeric(model$fn(start)), f0, tolerance = 1e-8)),
        isTRUE(all.equal(as.numeric(model$gr(start)), g0, tolerance = 1e-8))
      )
      ans <- results[[method]]
      x <- ans$par
      value <- as.numeric(model$fn(x))
      g <- max(abs(model$gr(x)))
      eigen_min <- if (hessian) {
        h <- stats::optimHess(
          x,
          model$fn,
          model$gr,
          control = list(ndeps = rep(1e-4, length(x)))
        )
        min(eigen(h, symmetric = TRUE, only.values = TRUE)$values)
      } else {
        NA_real_
      }
      data.frame(
        method,
        code = ans$convergence,
        objective = value,
        max_grad = g,
        min_eigen = eigen_min,
        fn_reported = ans$evaluations[[1]],
        gr_reported = ans$evaluations[[2]],
        median_ms = median(times[, method]),
        reason = ans$message,
        row.names = NULL
      )
    })
  )
  list(
    summary = summary,
    fits = results,
    elapsed_ms = times,
    max_par_diff = max(abs(results$fmm$par - results$nlminb$par))
  )
}
