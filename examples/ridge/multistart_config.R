# One design for fitting, selection and RTMB replay. The start-only control
# moves the same input as the bounded run, leaving growth free thereafter.
source("start_vectors.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1, all(args %in% c("--positive", "--bounded", "--control", "--ridge10", "--allretry")))
ridge10 <- "--ridge10" %in% args
allretry <- "--allretry" %in% args
bounded <- allretry || ridge10 || "--bounded" %in% args
control <- "--control" %in% args
positive <- bounded || control || "--positive" %in% args
prefix <- if (ridge10) "ridge10" else if (bounded) "bounded" else if (control) "bounded-control" else
  if (positive) "positive" else "multistart"
result <- function(tag) paste0("results/", prefix, "-", tag, ".csv")
min_z <- if (positive) mortality_floor else -Inf
limits <- c(10, 20)
g_bounds <- if (bounded) limits else c(-Inf, Inf)
original_starts <- starts
if (bounded || control) {
  starts[, "g"] <- pmin(limits[2], pmax(limits[1], starts[, "g"]))
  stopifnot(sum(starts != original_starts) == 1, starts[1, "g"] == 20,
            original_starts[1, "g"] == 21)
}
