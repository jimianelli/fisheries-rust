# Every fit gets a fresh Rust object and zero initial random effects.
options(warn = 2)
source("backend.R")
source("simulation_fit.R")
source("multistart_config.R")
workers <- as.integer(Sys.getenv("RIDGE_WORKERS", "4"))
stopifnot(workers >= 1, workers <= 16)

design <- data.frame(start = 1:10, original_starts)
if (positive) {
  stopifnot(isTRUE(all.equal(design, read.csv("results/multistart-starts.csv"), tolerance = 1e-14)))
} else write.csv(design, "results/multistart-starts.csv", row.names = FALSE)

if (ridge10) {
  stopifnot(isTRUE(all.equal(data.frame(start = 1:10, starts),
                             read.csv("results/bounded-starts.csv"), tolerance = 1e-14)))
} else if (bounded) write.csv(data.frame(start = 1:10, starts), result("starts"), row.names = FALSE)

original <- readRDS("build/sim-fits.rds")
ordinary <- subset(original, method == "Ordinary")
reference <- subset(ordinary, start_factor == 1.4)
stopifnot(identical(reference$id, 1:1000), all(table(ordinary$id, ordinary$start_factor) == 1))
run_starts <- function(i) {
  seed <- reference$seed[i]
  y <- simulate_fish(seed)$counts
  hash <- digest::digest(as.integer(y), algo = "sha256")
  stopifnot(identical(hash, reference$hash[i]))
  # For the start-only control the unchanged fits are already available.
  indices <- if (control) 1L else seq_len(nrow(starts))
  fits <- do.call(rbind, lapply(indices, function(j) {
    fit_sample(y, corrected = ridge10, start = starts[j, ], min_z = min_z, g_bounds = g_bounds)
  }))
  # Check both previously published starts before ranking the ten fits.
  if (!positive) {
    prior <- ordinary[ordinary$id == i, ]
    prior <- prior[match(c(1.4, 1.1), prior$start_factor), ]
    stopifnot(all(vapply(names(fits), function(k) identical(fits[[k]][1:2], prior[[k]]), logical(1))))
  }
  # Use the final, checked NLL in full precision. Exact ties favor the first start.
  valid <- which(fits$passed)
  stopifnot(all(is.finite(fits$nll[valid])))
  ranks <- rep(NA_integer_, nrow(fits))
  if (!control) ranks[valid] <- rank(fits$nll[valid], ties.method = "first")
  rows <- data.frame(id = i, seed, hash, start = seq_len(nrow(fits)), nll_rank = ranks, fits)
  if (!positive || ridge10) return(rows)
  # Fit the bounded fallback separately, so it never competes on NLL.
  rc <- fit_sample(y, TRUE, starts[1, ], min_z = min_z, g_bounds = g_bounds)
  rbind(rows, data.frame(id = i, seed, hash, start = 1L, nll_rank = NA_integer_, rc))
}
tic <- proc.time()[["elapsed"]]
batches <- vector("list", 10L)
for (i in seq_along(batches)) {
  ids <- 100L * (i - 1L) + 1:100
  attempts <- parallel::mclapply(ids, run_starts, mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(attempts, is.data.frame, logical(1))))
  batches[[i]] <- do.call(rbind, attempts)
  cat(sprintf("%d datasets, %d fits, %.1f seconds\n", max(ids), i * nrow(batches[[i]]),
              proc.time()[["elapsed"]] - tic))
}
fits <- do.call(rbind, batches)
ranked <- if (ridge10) fits else subset(fits, method == "Ordinary")
stopifnot(nrow(ranked) == (if (control) 1000L else 10000L), all(table(ranked$id, ranked$start) == 1),
          all(table(ranked$hash, ranked$start) == 1), control || all(ranked$passed == !is.na(ranked$nll_rank)),
          all(fits$g[fits$passed] > g_bounds[1] & fits$g[fits$passed] < g_bounds[2]),
          all(fits$initial_g >= g_bounds[1] & fits$initial_g <= g_bounds[2], na.rm = TRUE),
          all(fits$z[fits$passed] > min_z), all(fits$initial_z >= min_z, na.rm = TRUE))
if (ridge10) {
  # Start 1 must reproduce the previous single corrected fit in every detail.
  prior <- subset(readRDS("build/bounded.rds"), method == "Corrected")
  replay <- subset(fits, start == 1L)
  stopifnot(all(fits$method == "Corrected"), identical(prior$id, 1:1000),
            all(vapply(setdiff(names(fits), "nll_rank"),
                       function(k) identical(prior[[k]], replay[[k]]), logical(1))))
} else if (positive) stopifnot(identical(subset(fits, method == "Corrected")$id, 1:1000))
saveRDS(fits, paste0("build/", prefix, ".rds"))
print(with(fits, table(method, reason)))
print(with(fits, table(start, reason)))
print(with(fits, table(start, code, useNA = "ifany")))
print(with(fits, table(error)))
print(with(fits, table(warning_text)))
# Keep sufficient digits in the public log to distinguish near ties.
# R's decimal import can merge neighboring doubles. Preserve their exact
# binary values as hexadecimal too, so rankings can be audited from CSV.
fits$nll_hex <- ifelse(is.na(fits$nll), NA_character_, sprintf("%a", fits$nll))
fits$nll <- ifelse(is.na(fits$nll), NA_character_, sprintf("%.17g", fits$nll))
write.csv(fits, result("attempts"), row.names = FALSE)
