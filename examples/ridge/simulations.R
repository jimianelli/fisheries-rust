options(warn = 2)
source("backend.R")
source("simulation_fit.R")
workers <- as.integer(Sys.getenv("RIDGE_WORKERS", "4"))
stopifnot(workers >= 1, workers <= 16)
dir.create("results", showWarnings = FALSE)
tic <- proc.time()[["elapsed"]]
runs <- vector("list", 10L)
for (batch in seq_along(runs)) {
  ids <- (batch - 1L) * 100L + 1:100
  pairs <- parallel::mclapply(ids, simulate_pair, mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(pairs, is.data.frame, logical(1))))
  runs[[batch]] <- do.call(rbind, pairs)
  accumulated <- do.call(rbind, runs[seq_len(batch)])
  cat(sprintf("Completed %d pairs in %.1f seconds\n", max(ids), proc.time()[["elapsed"]] - tic))
  print(with(accumulated, table(method, reason, start_factor)))
}
fits <- do.call(rbind, runs)
stopifnot(nrow(fits) == 4000, all(table(fits$id, fits$method, fits$start_factor) == 1),
          length(unique(fits$hash)) == 1000, all(table(fits$hash, fits$method, fits$start_factor) == 1),
          identical(fits$hash[fits$method == "Ordinary"], fits$hash[fits$method == "Corrected"]))
saveRDS(fits, "build/sim-fits.rds")
write.csv(subset(fits, start_factor == 1.4), "results/sim-fits.csv", row.names = FALSE)
write.csv(subset(fits, start_factor == 1.1), "results/sim-start.csv", row.names = FALSE)
print(table(fits$error))
print(table(fits$warning_text))
print(table(fits$method, fits$code, fits$start_factor, useNA = "ifany"))
print(table(fits$method, fits$newton_steps))
print(summary(subset(fits, passed, c(gradient, min_eigen, inner_gradient, asymmetry))))
print(sessionInfo())
