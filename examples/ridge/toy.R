# Single-effect check from Kasper Kristensen's RTMB ridge correction vignette.
# Attach RTMB and dyn.load the compiled library before running this function.
run_toy <- function(out_dir) {
  set.seed(1)
  x <- 1 + rnorm(4)
  critical <- sqrt(2 * sum(x))
  # The ordinary determinant vanishes at the transition. Approach it on both
  # sides while keeping every point of the comparison finite.
  grid <- exp(seq(log(0.4), log(10), length.out = 201))
  offsets <- 10^seq(-3, -1, length.out = 21)
  grid <- sort(unique(c(grid[abs(grid - critical) >= 0.001],
                        critical - offsets, critical + offsets)))
  profiles <- list()
  for (correct in c(FALSE, TRUE)) {
    method <- if (correct) "Corrected" else "Ordinary"
    mark <- if (correct) RTMB:::Term else identity
    joint <- function(p) {
      -dnorm(p$u, log = TRUE) -
        sum(mark(dnorm(x, p$u^2, p$theta, log = TRUE)))
    }
    # Disable early stops on tiny objective changes close to the transition.
    ref <- RTMB::MakeADFun(joint, list(u = 1, theta = 1), random = "u",
                           random.start = 1, ridge.correct = correct, silent = TRUE,
                           inner.control = list(tol = 1e-12, tol10 = 0))
    rust <- function(theta) {
      .C("ridge_toy", x, as.double(theta), as.integer(correct), out = double(2))$out
    }
    native <- vapply(grid, rust, numeric(2))
    rtmb <- vapply(grid, function(t) c(ref$fn(t), ref$gr(t)), numeric(2))
    delta <- abs(native - rtmb)
    rel_gr <- max(delta[2, ] / pmax(1, abs(rtmb[2, ])))
    cat(sprintf("Toy %s: %d points, max |NLL gap| %.3g, max scaled gradient gap %.3g\n",
                method, length(grid), max(delta[1, ]), rel_gr))
    stopifnot(all(is.finite(delta)), max(delta[1, ]) < 1e-7, rel_gr < 1e-6)
    profiles[[method]] <- data.frame(theta = grid, method = method,
                                     rtmb = rtmb[1, ], rust = native[1, ])
  }
  # Only the corrected curve has a finite global minimum. Fit on the same
  # interval shown in the vignette and check the one-dimensional curvature.
  fit <- function(engine, fn, gr) {
    opt <- nlminb(1, fn, gr, lower = 0.4, upper = 10,
                  control = list(rel.tol = 1e-12))
    g <- as.numeric(gr(opt$par))
    h <- as.numeric(optimHess(opt$par, fn, gr))
    stopifnot(opt$convergence == 0L, abs(g) < 1e-4, is.finite(h), h > 0,
              opt$objective <= min(profiles$Corrected$rtmb))
    data.frame(engine, theta = opt$par, nll = opt$objective, gradient = g,
               hessian = h, critical, row.names = NULL)
  }
  fits <- rbind(fit("RTMB", ref$fn, ref$gr),
                fit("Rust", function(t) rust(t)[1], function(t) rust(t)[2]))
  print(fits)
  stopifnot(abs(diff(fits$theta)) < 1e-7, abs(diff(fits$nll)) < 1e-8,
            abs(diff(fits$hessian)) < 1e-5, abs(fits$theta - 1.154505) < 1e-6)
  write.csv(do.call(rbind, profiles), file.path(out_dir, "toy.csv"), row.names = FALSE)
  write.csv(fits, file.path(out_dir, "toy-fit.csv"), row.names = FALSE)
  invisible(fits)
}
