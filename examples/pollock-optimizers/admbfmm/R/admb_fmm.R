#' Minimize a smooth function using AD Model Builder's FMM algorithm
#'
#' Runs a dense, factored quasi-Newton method with an inexact line search.
#' The defaults follow an ADMB model phase. Supply an unconstrained objective
#' and its gradient on the same parameter scale.
#'
#' @param start Finite numeric vector of initial parameters. Names are preserved.
#' @param objective Function of the parameter vector returning a numeric scalar.
#' @param gradient Function returning the derivative in parameter order.
#'   A numeric matrix of the correct length is also accepted.
#' @param ... Extra arguments passed to both callbacks.
#' @param control Named list. `crit` sets the largest allowed absolute gradient
#'   component (default 1e-4). `eval.max` includes the initial evaluation
#'   (1001). `iter.max` limits search directions (1000). A line search stops
#'   when its trial count exceeds `imax` (30). `dfn` sets the initial expected
#'   decrease (0.01). Zero uses the initial objective and a negative number
#'   scales its absolute value. A nonpositive result becomes one.
#'   `min.improve` (0) sets the absolute change threshold over ten successive
#'   accepted values after iteration 15. Zero disables this check.
#' @param lower,upper Only infinite bounds are supported. For finite bounds,
#'   use a common unconstrained transformation or a box-constrained optimizer.
#' @return A list with `par`, `objective`, `gradient`, `max_gradient`,
#'   `iterations`, `evaluations` (function and gradient counts),
#'   `convergence` (zero for the gradient test) and `message`. A nonzero
#'   status returns the best finite point seen, including the start.
#'   If the initial evaluation is invalid the objective and gradient are NaN.
#'   Callback errors propagate. Check the Hessian separately.
#' @examples
#' fn <- function(x) sum((x - 2)^2)
#' gr <- function(x) 2 * (x - 2)
#' admb_fmm(c(a = 0, b = 1), fn, gr)
#' stats::nlminb(c(a = 0, b = 1), fn, gr)
#' @useDynLib admbfmm, .registration = TRUE, .fixes = "C_"
#' @export
admb_fmm <- function(
  start,
  objective,
  gradient,
  ...,
  control = list(),
  lower = -Inf,
  upper = Inf
) {
  if (
    !is.numeric(start) ||
      !is.null(dim(start)) ||
      !length(start) ||
      !all(is.finite(start))
  ) {
    stop("start must be a nonempty finite numeric vector")
  }
  if (!is.function(objective) || missing(gradient) || !is.function(gradient)) {
    stop("supply both objective and gradient functions")
  }
  if (
    !is.numeric(lower) ||
      !is.numeric(upper) ||
      !isTRUE(all(lower == -Inf)) ||
      !isTRUE(all(upper == Inf))
  ) {
    stop("FMM requires unconstrained parameters")
  }
  defaults <- c(
    crit = 1e-4,
    dfn = 0.01,
    min.improve = 0,
    eval.max = 1001,
    iter.max = 1000,
    imax = 30
  )
  if (
    !is.list(control) ||
      length(names(control)) != length(control) ||
      anyDuplicated(names(control)) ||
      !all(names(control) %in% names(defaults))
  ) {
    stop("control must be a named list of supported FMM controls")
  }
  for (key in names(control)) {
    value <- control[[key]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
      stop("each control must be a finite number")
    }
    defaults[[key]] <- value
  }
  limits <- defaults[4:6]
  if (
    defaults[1] <= 0 ||
      defaults[3] < 0 ||
      any(limits != trunc(limits) | limits < 1 | limits > .Machine$integer.max)
  ) {
    stop("invalid tolerance or iteration/evaluation limit")
  }
  x <- as.double(start)
  names(x) <- names(start)
  fn <- objective
  gr <- gradient
  if (...length() > 0L) {
    fn <- \(x) objective(x, ...)
    gr <- \(x) gradient(x, ...)
  }
  ans <- .Call(C_fmm_solve, x, fn, gr, defaults, environment())
  info <- ans[[3L]]
  code <- ans[[4L]]
  messages <- c(
    "gradient tolerance reached",
    "evaluation limit reached",
    "iteration limit reached",
    "line search limit exceeded",
    "insufficient objective improvement",
    "non-descent direction",
    "invalid step length or trial point",
    "non-finite objective or gradient"
  )
  g <- ans[[2L]]
  names(g) <- names(start)
  list(
    par = ans[[1L]],
    objective = info[1L],
    gradient = g,
    max_gradient = max(abs(g)),
    iterations = as.integer(info[2L]),
    evaluations = c(
      "function" = as.integer(info[3L]),
      gradient = as.integer(info[3L])
    ),
    convergence = code,
    message = messages[code + 1L]
  )
}
