fn <- \(x, target = 0) sum((x - target)^2)
gr <- \(x, target = 0) 2 * (x - target)

test_that("a named start, extra arguments and a row gradient work", {
  start <- c(a = 3L, b = 5L)
  fit <- admb_fmm(start, fn, \(x, target) t(gr(x, target)), target = 2)
  expect_identical(fit$convergence, 0L)
  expect_named(fit$gradient, names(start))
  expect_equal(fit$par, c(a = 2, b = 2), tolerance = 1e-6)
  expect_lt(fit$max_gradient, 1e-4)
  expect_equal(fit$objective, fn(fit$par, 2))
  expect_equal(fit$gradient, gr(fit$par, 2))
  expect_identical(start, c(a = 3L, b = 5L))
})

test_that("trial vectors remain distinct, even when callbacks retain them", {
  points <- list()
  seen <- function(x) {
    points[[length(points) + 1L]] <<- x
    0.005 * x * x - 1
  }
  fit <- admb_fmm(5, seen, \(x) 0.01 * x)
  expect_identical(fit$evaluations, c("function" = 6L, gradient = 6L))
  expect_equal(unlist(points)[1:3], c(5, 4.95, 4.45))
  expect_identical(points[[6]], fit$par)
  expect_identical(fit$iterations, 4L)
})

test_that("stationary starts, limits and non-finite evaluations are distinct", {
  expect_identical(admb_fmm(0, fn, gr)$iterations, 0L)
  fit <- admb_fmm(1, fn, gr, control = list(eval.max = 1))
  expect_identical(fit$convergence, 1L)
  expect_equal(fit$objective, 1)
  expect_identical(fit$gradient, 2)
  fit <- admb_fmm(2, \(x) if (x == 2) fn(x) else Inf, gr)
  expect_identical(fit$convergence, 7L)
  expect_identical(fit$par, 2)
  expect_identical(fit$objective, 4)
  expect_identical(fit$gradient, 4)
  fit <- admb_fmm(1, fn, \(x) NA_real_)
  expect_identical(fit$convergence, 7L)
  expect_identical(is.nan(fit$objective), TRUE)
})

test_that("invalid controls, dimensions, bounds and R callback errors propagate", {
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    admb_fmm(1, fn, gr, control = list(unknown = 2))
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    admb_fmm(1, fn, gr, control = list(eval.max = 2.5))
  )
  expect_snapshot(cran = TRUE, error = TRUE, admb_fmm(1, fn, gr, lower = 0))
  expect_snapshot(cran = TRUE, error = TRUE, admb_fmm(1, \(x) c(1, 2), gr))
  expect_snapshot(cran = TRUE, error = TRUE, admb_fmm(1:2, fn, \(x) 1))
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    admb_fmm(1, fn, \(x) stop("callback test"))
  )
  expect_identical(admb_fmm(0, fn, gr)$convergence, 0L)
})

test_that("success reports the stationary point, even after a lower rejected trial", {
  a <- c(-1, -9.975, 47.625, -64.575, 27.675)
  f <- \(x) sum(a * x^(1:5))
  g <- \(x) sum(a * (1:5) * x^(0:4))
  fit <- admb_fmm(0, f, g, control = list(dfn = 0.5))
  expect_identical(fit$convergence, 0L)
  expect_equal(fit$par, 2 / 3)
  expect_lt(abs(g(fit$par)), 1e-4)
  expect_equal(fit$objective, f(fit$par))
})
