# Five-period EBS pollock, same starting metric as the bridge's variance model.
# Use Rscript --vanilla blocks.R /path/to/rtmb-engine-probe 4
options(warn = 2, digits = 16)
args <- commandArgs(trailingOnly = TRUE)
probe_dir <- normalizePath(args[1], mustWork = TRUE)
pairs <- as.integer(args[2])
stopifnot(pairs == 1L || (pairs > 1L && pairs %% 2L == 0L))
results_dir <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
)))
if (pairs == 1L) {
  results_dir <- file.path(results_dir, ".tmp")
}
dir.create(results_dir, showWarnings = FALSE)
source(file.path(probe_dir, "fit-pm-blocks.R"))
library(admbfmm)
input <- pm_blocks_inputs()
archive <- readRDS(file.path(probe_dir, "results", "pm-blocks.rds"))
stopifnot(
  identical(archive$block_starts, input$block_starts),
  identical(archive$block_rows, input$block_rows),
  identical(input$block_starts, c(1964L, 1980L, 1991L, 2000L, 2011L))
)
reference <- archive$fits$Rust
threads <- 8L
tick <- function() unname(proc.time()[["elapsed"]])

# x = start + solve(R, z), R'R = initial Schur complement with the two
# log-variance blocks replaced by independent Gaussian expected information.
initial_scale <- function(obj, start, mode, joint_hessian, random) {
  x <- numeric(length(start) + length(random))
  x[-random] <- start
  x[random] <- mode(start)
  J <- joint_hessian(x)
  S <- J[-random, -random] -
    J[-random, random] %*% solve(J[random, random], J[random, -random])
  idx <- which(names(start) %in% pm_var_keys)
  stopifnot(identical(names(start)[idx], pm_var_keys), length(idx) == 2L)
  S[idx, ] <- 0
  S[, idx] <- 0
  diag(S)[idx] <- length(random) / (2 * length(idx))
  L <- tryCatch(chol(S), error = function(e) NULL)
  if (is.null(L)) {
    eg <- eigen(S, symmetric = TRUE)
    S <- tcrossprod(sweep(eg$vectors, 2, sqrt(pmax(abs(eg$values), 0.1)), "*"))
    L <- chol(S)
    message(
      "Indefinite starting Schur complement. Using bridge eigenvalue adjustment."
    )
  }
  L
}

solver <- function(method) {
  force(method)
  function(obj, start, mode, joint_hessian, random) {
    stopifnot(
      identical(start, reference$start),
      identical(random, reference$random),
      length(start) == 427L,
      length(random) == 120L
    )
    t0 <- tick()
    start_nll <- obj$fn(start)
    stopifnot(abs(start_nll - reference$fit$trace$value[1]) < 1e-7)
    L <- initial_scale(obj, start, mode, joint_hessian, random)
    decode <- function(z) start + as.numeric(backsolve(L, z))
    nfn <- ngr <- 0L
    fn <- function(z) {
      nfn <<- nfn + 1L
      obj$fn(decode(z))
    }
    gr <- function(z) {
      ngr <<- ngr + 1L
      backsolve(L, as.numeric(obj$gr(decode(z))), transpose = TRUE)
    }
    zero <- numeric(length(start))
    budget <- list(iter.max = 1000L, eval.max = 1001L)
    t1 <- tick()
    fit <- switch(
      method,
      FMM = admb_fmm(zero, fn, gr, control = budget),
      nlminb = stats::nlminb(
        zero,
        fn,
        gr,
        control = c(budget, list(rel.tol = 1e-10))
      )
    )
    t2 <- tick()
    theta <- decode(fit$par)
    value <- obj$fn(theta)
    g <- obj$gr(theta)
    raw <- list(
      par = theta,
      objective = value,
      gradient = g,
      score = max(abs(g)),
      scaled = max(abs(backsolve(L, g, transpose = TRUE))),
      code = fit$convergence,
      message = fit$message,
      iterations = fit$iterations,
      fn = nfn,
      gr = ngr,
      reported = fit$evaluations
    )
    cat(sprintf(
      "%s raw: code %d (%s), %d/%d calls, NLL %.12f, max |g| %.5g, scaled %.5g, %.3fs\n",
      method,
      raw$code,
      raw$message,
      nfn,
      ngr,
      value,
      raw$score,
      raw$scaled,
      t2 - t1
    ))
    stopifnot(
      is.finite(value),
      abs(value - fit$objective) < 1e-7,
      all(is.finite(g))
    )
    # Treat both stops alike. Use a direct AD marginal Hessian to take a
    # Newton step only when the original-coordinate score exceeds the goal.
    t3 <- tick()
    raw$min_eigen <- NA_real_
    steps <- 0L
    polish_calls <- 0L
    while (max(abs(g)) >= 1e-6 && steps < 4L) {
      H <- obj$marginal_hessian(theta, method = "ad", threads = threads)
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
        polish_calls <- polish_calls + 1L
        if (
          is.finite(trial_value) &&
            trial_value <= value + 32 * .Machine$double.eps * max(1, abs(value))
        ) {
          break
        }
        alpha <- alpha / 2
        if (alpha < 2^-20) stop("Post-stop Newton line search failed.")
      }
      theta <- trial
      value <- trial_value
      g <- obj$gr(theta)
      steps <- steps + 1L
    }
    t4 <- tick()
    cat(sprintf(
      "%d Newton steps, max |g| %.5g, %.3fs\n",
      steps,
      max(abs(g)),
      t4 - t3
    ))
    stopifnot(max(abs(g)) < 1e-6, exp(theta["log_var_F"]) > 1e-6)
    list(
      par = theta,
      objective = value,
      gradient = g,
      iterations = fit$iterations,
      raw = raw,
      steps = steps,
      polish_calls = polish_calls,
      start_nll = start_nll,
      times = c(
        scale = t1 - t0,
        solver = t2 - t1,
        raw_check = t3 - t2,
        polish = t4 - t3
      )
    )
  }
}

build <- system.time(native <- build_probe(extended_workspace = TRUE))[[
  "elapsed"
]]
cat("Probe built in", build, "seconds with", native$rust, "\n")
save_table <- function(x, name) {
  write.csv(x, file.path(results_dir, name), row.names = FALSE)
}
timings <- derived <- comparisons <- list()
for (pair in seq_len(pairs)) {
  order <- if (pair %% 2L) c("FMM", "nlminb") else c("nlminb", "FMM")
  for (method in order) {
    invisible(gc())
    cat("Pair", pair, "method", method, "\n")
    run <- pm_laplace_one(
      "Rust",
      input,
      native,
      threads = threads,
      both = TRUE,
      make_ref = pm_centered_model,
      make_tape = pm_centered_tape,
      make_outputs = pm_variance_outputs,
      optimizer = solver(method),
      hessian_inner_tol = 1e-11
    )
    a <- run$fit
    r <- a$raw
    if (is.na(r$min_eigen)) {
      r$min_eigen <- run$min_eigen
    }
    stopifnot(all(run$checks$passed), identical(run$start, reference$start))
    stats <- data.frame(
      pair,
      position = match(method, order),
      method,
      threads = run$hessian_info$threads,
      build_s = build,
      capture = run$seconds[["capture"]],
      setup = run$seconds[["setup"]],
      t(a$times),
      optimize = run$seconds[["optimize"]],
      hessian = run$hessian_s,
      checks = run$seconds[["curvature"]] - run$hessian_s,
      outputs = run$seconds[["outputs"]],
      total = run$seconds[["total"]],
      start_nll = a$start_nll,
      code = r$code,
      message = r$message,
      iterations = r$iterations,
      fn = r$fn,
      gr = r$gr,
      reported_fn = r$reported[[1]],
      reported_gr = r$reported[[2]],
      raw_nll = r$objective,
      raw_max_grad = r$score,
      raw_max_scaled_grad = r$scaled,
      raw_min_eigen = r$min_eigen,
      steps = a$steps,
      polish_fn = a$polish_calls,
      nll = a$objective,
      max_grad = max(abs(a$gradient)),
      min_eigen = run$min_eigen,
      inner_score = run$inner_score,
      inner_pivot = run$output$min_chol,
      var_rec = run$output$components$variance[1],
      var_F = run$output$components$variance[2]
    )
    timings[[length(timings) + 1L]] <- stats
    save_table(do.call(rbind, timings), "timing.csv")
    derived[[length(derived) + 1L]] <- data.frame(
      pair,
      method,
      term = rownames(run$output$derived),
      run$output$derived,
      ref_estimate = reference$output$derived[, "estimate"],
      ref_se = reference$output$derived[, "se"]
    )
    save_table(do.call(rbind, derived), "derived.csv")
    err <- pm_laplace_check(run, reference)
    comparisons[[length(comparisons) + 1L]] <- data.frame(
      pair,
      method,
      t(err),
      raw_nll_delta = r$objective - reference$fit$objective,
      raw_par_delta = max(abs(r$par - reference$fit$par))
    )
    save_table(do.call(rbind, comparisons), "comparison.csv")
    if (pair == 1L) saveRDS(run, file.path(results_dir, paste0(method, ".rds")))
  }
}
print(aggregate(
  cbind(solver, polish, optimize, hessian, total) ~ method,
  do.call(rbind, timings),
  median
))
