# Refit the four other parameters at fixed growth, walking in both directions
# as in TMB::tmbprofile. Use identical g values across engines, even if the
# ordinary fits stop at different ridges. Retain failed points for diagnosis.
profile_fish <- function(obj, fit, engine, corrected) {
  stopifnot(engine %in% c("RTMB", "Rust"), length(fit$par) == 5L)
  center <- if (corrected) 14.94013 else 14.85521
  nuisance <- fit$par[-1]
  names(nuisance) <- c("z", "logsdrate", "meanw", "logsdw")

  if (engine == "RTMB") {
    env <- obj$env
    saved <- mget(c("last.par", "last.par.best", "last.par.ok", "value.best"), env)
    on.exit(list2env(saved, env))
    mode <- function() env$last.par.best[env$random]
    reset <- function(u) {
      env$value.best <- Inf
      env$last.par.best[env$random] <- u
    }
  } else {
    mode <- obj$mode
    reset <- obj$reset
  }
  initial <- mode()
  if (engine == "Rust") on.exit(reset(initial))

  point <- function(i, par) {
    g <- center + i * 0.005
    fn <- function(x) as.numeric(obj$fn(c(g = g, x)))
    gr <- function(x) as.numeric(obj$gr(c(g = g, x))[-1])
    warnings <- 0L
    code <- NA_integer_
    steps <- 0L
    value <- raw_value <- mgc <- curvature <- NA_real_
    issue <- message <- ""
    withCallingHandlers(tryCatch({
      a <- nlminb(par, fn, gr, control = list(step.min = 0.001))
      code <- a$convergence
      message <- a$message
      raw_value <- a$objective
      par <- a$par
      value <- fn(par)
      grad <- gr(par)
      mgc <- max(abs(grad))

      # Relative convergence of the objective can leave sizable gradients.
      # Use central differences of the four free scores for a local Newton
      # step, accepting only an improved score at essentially no loss of fit.
      if (corrected) repeat {
        h <- 1e-6
        D <- vapply(seq_along(par), function(j) {
          step <- (seq_along(par) == j) * h
          (gr(par + step) - gr(par - step)) / (2 * h)
        }, numeric(4))
        H <- (D + t(D)) / 2
        curvature <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
        if (mgc < 1e-4 || curvature <= 0 || steps >= 3L) break
        next_par <- par - drop(solve(H, grad))
        next_value <- fn(next_par)
        next_grad <- gr(next_par)
        if (!all(is.finite(c(next_value, next_grad))) ||
            next_value > value + 1e-7 || max(abs(next_grad)) >= mgc) break
        par <- next_par
        value <- next_value
        grad <- next_grad
        mgc <- max(abs(grad))
        steps <- steps + 1L
      }
    }, error = function(e) issue <<- conditionMessage(e)),
    warning = function(w) {
      warnings <<- warnings + 1L
      invokeRestart("muffleWarning")
    })
    row <- data.frame(engine, method = if (corrected) "Corrected" else "Ordinary",
                      g, as.list(par), nll = value, gradient = mgc, code, warnings,
                      newton_steps = steps, min_eigen = curvature,
                      nlminb_nll = raw_value, message, error = issue)
    list(row = row, par = par)
  }

  rows <- list()
  for (direction in c(1, -1)) {
    reset(initial)
    par <- nuisance
    for (i in direction * 0:40) {
      u <- mode()
      reset(u)
      p <- point(i, par)
      if (is.finite(p$row$nll)) par <- p$par
      if (i != 0 || direction == 1) rows[[length(rows) + 1L]] <- p$row
    }
  }
  result <- do.call(rbind, rows)
  result[order(result$g), ]
}
