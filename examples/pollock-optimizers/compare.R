# Run from this directory. First argument = rtmb-engine-probe directory.
# Additional arguments select the number of pairs, then a subset of cases.
options(warn = 2, digits = 16)
args <- commandArgs(trailingOnly = TRUE)
probe <- normalizePath(args[1], mustWork = TRUE)
pairs <- as.integer(args[2])
cases <- if (length(args) > 2) {
  args[-(1:2)]
} else {
  c("fixed", "recruitment", "rtmb", "scaled")
}
stopifnot(
  pairs == 1L || (pairs > 1L && pairs %% 2L == 0L),
  length(cases) > 0,
  all(cases %in% c("fixed", "rtmb", "scaled", "recruitment"))
)
source(file.path(probe, "fit-pm-laplace.R"))
library(admbfmm)
tick <- function() unname(proc.time()[["elapsed"]])
input <- pm_inputs()
archive <- pm_archive_check(input)
stopifnot(length(archive) == 26L, max(archive) < .0006)
cat(
  "Verified 26 archive fields, largest percent difference",
  max(archive),
  "\n"
)
out <- if (pairs == 1L) ".scratch" else "results"
dir.create(out, showWarnings = FALSE)
write.csv(
  data.frame(field = names(archive), max_percent = archive),
  file.path(out, "archive.csv"),
  row.names = FALSE
)
fixed <- readRDS(file.path(probe, "results", "pm-fit.rds"))$fits$Rust
recruit <- readRDS(file.path(probe, "results", "pm-laplace.rds"))$fits$Rust
stopifnot(
  abs(fixed$fit$objective - 7940.71590225174) < 1e-8,
  abs(recruit$fit$objective - 8047.0590838724) < 1e-8
)
threads <- 8L
build <- system.time(native <- build_probe(large_hessian_graph = TRUE))[[
  "elapsed"
]]
cat("Rust and C++ bridge compiled in", build, "seconds", native$rust, "\n")
capture.output(sessionInfo(), file = file.path(out, "session.txt"))

source("search.R")

# Reuse the actual model constructors, numerical checks and reporting code.
# A private closure substitutes the optimizer in pm_fit_one for this call.
one_fit <- function(case, method) {
  if (case == "recruitment") {
    optimizer <- function(obj, start, mode, joint_hessian, random) {
      fit_solver(
        obj,
        start,
        method,
        case,
        joint_hessian,
        recruit,
        mode,
        random,
        threads
      )
    }
    pm_laplace_one(
      "Rust",
      input,
      native,
      threads = threads,
      optimizer = optimizer
    )
  } else {
    run <- pm_fit_one
    pm_optimize <- function(obj, hessian, start) {
      fit_solver(obj, start, method, case, hessian, fixed)
    }
    environment(run) <- environment()
    run(if (case == "rtmb") "RTMB" else "Rust", input, native)
  }
}

compare_case <- function(case) {
  is_re <- case == "recruitment"
  reference <- if (is_re) recruit else fixed
  # The saved recruitment fit omits its large Hessian. Reconstruct it once
  # outside the timing loop at the checked archived optimum for the full
  # bridge comparison, including elementwise Hessian and SE agreement.
  if (is_re && is.null(reference$H)) {
    ref <- pm_recruitment_model(input)
    obj <- select_rtmb_engine(
      ref,
      engine = "rust",
      random_solver = "sparse",
      sparse_derivatives = "graph",
      sparse_factor = "rust",
      native = native,
      trials = 0L
    )
    x <- reference$fit$par
    stopifnot(
      obj$engine == "rust",
      obj$engine_report$validation$passed,
      abs(obj$fn(x) - reference$fit$objective) < 1e-7,
      max(abs(obj$gr(x))) < 1e-6
    )
    reference$H <- obj$marginal_hessian(x, method = "ad", threads = threads)
    se <- sqrt(diag(chol2inv(chol(reference$H))))
    stopifnot(max(abs(se / reference$output$fixed_se - 1)) < 1e-6)
    rm(ref, obj)
  }
  timings <- derived <- comparisons <- list()
  save_table <- function(rows, suffix) {
    write.csv(
      do.call(rbind, rows),
      file.path(out, paste0(case, "-", suffix, ".csv")),
      row.names = FALSE
    )
  }
  for (pair in seq_len(pairs)) {
    order <- if (pair %% 2L) c("FMM", "nlminb") else c("nlminb", "FMM")
    # Rerun the published fixed-effect Newton method on the current stack.
    if (case == "fixed") {
      order <- if (pair %% 2L) c(order, "Newton") else c("Newton", order)
    }
    for (method in order) {
      cat("Starting", case, pair, method, "\n")
      invisible(gc())
      run <- one_fit(case, method)
      a <- run$fit
      r <- a$raw
      if (is.na(r$min_eigen)) {
        r$min_eigen <- run$min_eigen
      }
      stopifnot(
        identical(run$start, reference$start),
        r$min_eigen > 0,
        run$min_eigen > 0,
        max(abs(a$gradient)) < 1e-6
      )
      if (is_re) {
        stopifnot(all(run$checks$passed))
        err <- pm_laplace_check(run, reference)
        d <- run$output$derived
        dr <- reference$output$derived
      } else {
        d <- run$derived
        dr <- reference$derived
        err <- c(
          nll = abs(a$objective - reference$fit$objective),
          fixed = max(abs(a$par - reference$fit$par)),
          fixed_se_relative = max(abs(run$se / reference$se - 1)),
          derived_relative = max(abs(d / dr - 1))
        )
        stopifnot(all(err < c(1e-7, 1e-5, 1e-5, 1e-6)))
      }
      stats <- data.frame(
        pair,
        position = match(method, order),
        method,
        threads = if (is_re) run$hessian_info$threads else 1L,
        build_s = build,
        capture = run$seconds[["capture"]],
        setup = run$seconds[[2]],
        t(a$times),
        optimize = run$seconds[["optimize"]],
        diagnostics = if (is_re) {
          sum(run$seconds[c("curvature", "outputs")])
        } else {
          run$seconds[["diagnostics"]]
        },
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
        inner_score = if (is_re) run$inner_score else NA_real_
      )
      timings[[length(timings) + 1L]] <- stats
      derived[[length(derived) + 1L]] <- data.frame(
        pair,
        method,
        term = rownames(d),
        d,
        ref_estimate = dr[, "estimate"],
        ref_se = dr[, "se"]
      )
      comparisons[[length(comparisons) + 1L]] <- data.frame(
        pair,
        method,
        t(err),
        raw_nll_delta = r$objective - reference$fit$objective,
        raw_par_delta = max(abs(r$par - reference$fit$par))
      )
      save_table(timings, "timing")
      save_table(derived, "derived")
      save_table(comparisons, "comparison")
      if (pair == 1L) {
        saveRDS(
          run[names(run) != "H"],
          file.path(out, paste0(case, "-", method, ".rds"))
        )
      }
      cat(sprintf(
        "Completed %s %s in %.3f s. Min eigenvalue %.7g\n",
        case,
        method,
        stats$total,
        stats$min_eigen
      ))
      rm(run)
    }
  }
  print(aggregate(
    cbind(solver, polish, optimize, total) ~ method,
    do.call(rbind, timings),
    median
  ))
}
for (case in cases) {
  compare_case(case)
}
