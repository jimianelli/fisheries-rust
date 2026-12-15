# Explain the largest growth error. Reconstruct the age contributions in
# each size bin, summed over hauls, with the original data and fitted modes.
options(warn = 2)
source("backend.R")
source("simulation_fit.R")
source("start_vectors.R")
decisions <- read.csv("results/positive-fits.csv")
case <- decisions[which.max(abs(decisions$g - truth[["g"]])), ]
d <- simulate_fish(case$seed)
stopifnot(identical(case$hash, digest::digest(as.integer(d$counts), algo = "sha256")))
fits <- readRDS("build/positive.rds")
tested <- subset(fits, id == case$id & passed & (method == "Corrected" | nll_rank == 1))
components <- function(method, p, logw) {
  size <- 1:100
  w <- rowSums(exp(matrix(logw, 4, 100)))
  age <- vapply(1:4, function(a) {
    w[a] * exp(-p[["z"]] * a) * dnorm(size, p[["g"]] * a, exp(p[["logsdrate"]]) * a)
  }, numeric(100))
  colnames(age) <- paste0("age", 1:4)
  data.frame(id = case$id, method, g = p[["g"]], z = p[["z"]], size,
             observed = rowSums(d$counts), expected = rowSums(age), age)
}
results <- list(components("Generated", truth, d$logw))
for (j in seq_len(nrow(tested))) {
  fit <- tested[j, ]
  replay <- fit_sample(d$counts, fit$method == "Corrected", starts[fit$start, ],
                       retain_modes = TRUE, min_z = mortality_floor)
  stopifnot(replay$row$passed, identical(replay$row$nll, fit$nll))
  results[[j + 1]] <- components(fit$method, unlist(fit[names(truth)]), replay$modes)
}
example <- do.call(rbind, results)
stopifnot(all(is.finite(example$expected)), all(example$expected >= 0))
print(aggregate(cbind(observed, expected, age1, age2, age3, age4) ~ method + g + z, example, sum))
write.csv(example, "results/positive-example.csv", row.names = FALSE)
