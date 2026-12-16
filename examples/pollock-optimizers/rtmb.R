# Run with Rscript in a clean process. The upstream configuration clears
# the global workspace, so keep this driver's bindings in a local scope.
local({
  options(warn = 2, digits = 12)
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) {
    stop("Supply the pinned rtmb_ebswp checkout.")
  }
  upstream <- normalizePath(args[1], mustWork = TRUE)
  pairs <- if (length(args) > 1) as.integer(args[2]) else 4L
  stopifnot(pairs > 0, pairs %% 2L == 0)
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  here_dir <- dirname(normalizePath(sub("^--file=", "", script)))
  setwd(here_dir)
  pins <- read.table("results/upstream.sha256", col.names = c("hash", "path"))
  stopifnot(identical(
    as.character(tools::sha256sum(file.path(upstream, pins$path))),
    pins$hash
  ))
  published <- jsonlite::read_json(
    "../../pollock-bridge/benchmark.json",
    simplifyVector = TRUE
  )
  expected <- subset(published$estimates, engine == "RTMB")
  library(admbfmm)
  tick <- function() unname(proc.time()[["elapsed"]])
  source("search.R", local = TRUE)
  setwd(upstream)
  here::i_am("R/config.R")
  sys.source("R/config.R", envir = .GlobalEnv)
  setwd(here_dir)
  stopifnot(
    length(obj$par) == 1205L,
    sum(names(obj$par) == "log_q_ats") == 1L,
    abs(obj$fn(obj$par) - published$initial$archived_nll) < 1e-7,
    max(abs(obj$gr(obj$par))) < 1e-5
  )
  start <- obj$par + 0.005 * sin(seq_along(obj$par))
  start[names(start) == "log_q_ats"] <- start[names(start) == "log_q_ats"] +
    0.05
  ref <- list(start = start, anchor = unlist(published$initial))

  # Each recording has its own copy of the likelihood's reporting flag.
  tape <- function(quantity) {
    model <- new.env(parent = .GlobalEnv)
    model$data <- data
    model$data$return_nll_only <- quantity == "nll"
    model$rpm <- rpm
    environment(model$rpm) <- model
    f <- switch(
      quantity,
      nll = model$rpm,
      SSB = eval(quote(function(p) rpm(p)$SSB["2024"]), model),
      pred_catch = eval(quote(function(p) rpm(p)$pred_catch["2024"]), model)
    )
    RTMB::MakeADFun(f, parms, map = map_obj, silent = TRUE)
  }

  one_fit <- function(method, pair) {
    invisible(gc())
    t0 <- tick()
    likelihood <- tape("nll")
    reports <- lapply(expected$quantity, tape)
    fit <- fit_solver(likelihood, start, method, "rtmb", likelihood$he, ref)
    h <- likelihood$he(fit$par)
    L <- chol(h)
    smallest <- min(eigen(h, symmetric = TRUE, only.values = TRUE)$values)
    se <- sqrt(diag(chol2inv(L)))
    out <- vapply(
      reports,
      function(o) {
        g <- as.numeric(o$gr(fit$par))
        c(
          estimate = as.numeric(o$fn(fit$par)),
          se = sqrt(sum(forwardsolve(t(L), g)^2))
        )
      },
      numeric(2)
    )
    elapsed <- tick() - t0
    max_grad <- max(abs(fit$gradient))
    stopifnot(
      fit$raw$code == 0L,
      max_grad < 1e-6,
      smallest > 0,
      all(se > 0),
      abs(fit$objective - published$refits$nll[1]) < 1e-7,
      max(
        abs(out[1, ] / expected$estimate - 1),
        abs(out[2, ] / expected$se - 1)
      ) <
        1e-6
    )
    data.frame(
      pair,
      method,
      solver = unname(fit$times["solver"]),
      total = elapsed,
      code = fit$raw$code,
      raw_max_grad = fit$raw$score,
      steps = fit$steps,
      nll = fit$objective,
      max_grad,
      min_eigen = smallest,
      SSB = out[1, 1],
      SSB_se = out[2, 1],
      pred_catch = out[1, 2],
      pred_catch_se = out[2, 2],
      row.names = NULL
    )
  }
  runs <- lapply(seq_len(pairs), function(i) {
    order <- if (i %% 2L) c("FMM", "nlminb") else c("nlminb", "FMM")
    do.call(rbind, lapply(order, one_fit, pair = i))
  })
  runs <- do.call(rbind, runs)
  write.csv(runs, "results/public-rtmb.csv", row.names = FALSE)
  print(aggregate(
    cbind(solver, total, raw_max_grad, max_grad, min_eigen) ~ method,
    data = runs,
    FUN = median
  ))
})
