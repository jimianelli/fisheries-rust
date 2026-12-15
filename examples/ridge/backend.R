dyn.load("build/ridge.so")
rust_model <- function(corrected) {
  stopifnot(identical(dim(counts), c(100L, 100L)), all(counts >= 0))
  y <- as.double(counts)
  offset <- sum(lgamma(y + 1))
  best <- Inf
  u <- double(400)
  evaluate <- function(p, gradient, init = u) {
    stopifnot(length(p) == 5L, length(init) == 400L)
    .C("ridge_fish", as.double(p), y, offset, as.integer(corrected),
       as.integer(gradient), modes = as.double(init), out = double(7))
  }
  fn <- function(p) {
    res <- evaluate(p, FALSE)
    value <- res$out[1]
    if (is.finite(value) && value < best) {
      best <<- value
      u <<- res$modes
    }
    value
  }
  gr <- function(p) evaluate(p, TRUE)$out[2:6]
  reset <- function(init) {
    best <<- Inf
    u <<- init
  }
  list(fn = fn, gr = gr, mode = function() u, reset = reset, evaluate = evaluate)
}
