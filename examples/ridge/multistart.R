# Every fit gets a fresh Rust object and zero initial random effects.
options(warn = 2)
source("backend.R")
source("simulation_fit.R")
workers <- as.integer(Sys.getenv("RIDGE_WORKERS", "4"))
stopifnot(workers >= 1, workers <= 16)

# Keep the original and closer starts, then vary all five inputs independently.
# The eight additional rows use each of eight levels once per column.
extra <- cbind(
  g         = c(14.4, 16.8, 12.0, 18.0, 13.2, 15.6, 10.8, 19.2),
  z         = c(0.65, 1.35, 1.05, 0.55, 1.25, 0.85, 1.15, 0.95),
  logsdrate = log(c(4.75, 3.25, 4.25, 5.75, 2.25, 5.25, 3.75, 2.75)),
  meanw     = c(2.1, 1.5, 2.7, 1.9, 2.3, 1.3, 1.7, 2.5),
  logsdw    = log(c(1.7, 2.5, 1.3, 2.3, 1.9, 1.5, 2.7, 2.1))
)
starts <- rbind(1.4 * truth, 1.1 * truth, extra)
stopifnot(identical(colnames(starts), names(truth)), !anyDuplicated(starts, MARGIN = 1),
          all(apply(extra, 2, function(x) length(unique(x))) == 8L))
write.csv(data.frame(start = 1:10, starts), "results/multistart-starts.csv", row.names = FALSE)

original <- readRDS("build/sim-fits.rds")
ordinary <- subset(original, method == "Ordinary")
reference <- subset(ordinary, start_factor == 1.4)
stopifnot(identical(reference$id, 1:1000), all(table(ordinary$id, ordinary$start_factor) == 1))
run_starts <- function(i) {
  seed <- reference$seed[i]
  y <- simulate_fish(seed)$counts
  hash <- digest::digest(as.integer(y), algo = "sha256")
  stopifnot(identical(hash, reference$hash[i]))
  fits <- do.call(rbind, lapply(seq_len(nrow(starts)), function(j) {
    fit_sample(y, FALSE, starts[j, ])
  }))
  # Check both previously published starts before ranking the ten fits.
  prior <- ordinary[ordinary$id == i, ]
  prior <- prior[match(c(1.4, 1.1), prior$start_factor), ]
  stopifnot(all(vapply(names(fits), function(k) identical(fits[[k]][1:2], prior[[k]]), logical(1))))
  # Use the final, checked NLL in full precision. Exact ties favor the first start.
  valid <- which(fits$passed)
  stopifnot(all(is.finite(fits$nll[valid])))
  ranks <- rep(NA_integer_, nrow(fits))
  ranks[valid] <- rank(fits$nll[valid], ties.method = "first")
  data.frame(id = i, seed, hash, start = seq_len(nrow(fits)), nll_rank = ranks, fits)
}
tic <- proc.time()[["elapsed"]]
batches <- vector("list", 10L)
for (i in seq_along(batches)) {
  ids <- 100L * (i - 1L) + 1:100
  attempts <- parallel::mclapply(ids, run_starts, mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(attempts, is.data.frame, logical(1))))
  batches[[i]] <- do.call(rbind, attempts)
  cat(sprintf("%d datasets, %d fits, %.1f seconds\n", max(ids), 10 * max(ids),
              proc.time()[["elapsed"]] - tic))
}
fits <- do.call(rbind, batches)
stopifnot(nrow(fits) == 10000L, all(table(fits$id, fits$start) == 1),
          all(table(fits$hash, fits$start) == 1), all(fits$passed == !is.na(fits$nll_rank)))
saveRDS(fits, "build/multistart.rds")
print(with(fits, table(start, reason)))
print(with(fits, table(start, code, useNA = "ifany")))
print(with(fits, table(error)))
print(with(fits, table(warning_text)))
# Keep sufficient digits in the public log to distinguish near ties.
# R's decimal import can merge neighboring doubles. Preserve their exact
# binary values as hexadecimal too, so rankings can be audited from CSV.
fits$nll_hex <- ifelse(is.na(fits$nll), NA_character_, sprintf("%a", fits$nll))
fits$nll <- ifelse(is.na(fits$nll), NA_character_, sprintf("%.17g", fits$nll))
write.csv(fits, "results/multistart-attempts.csv", row.names = FALSE)
