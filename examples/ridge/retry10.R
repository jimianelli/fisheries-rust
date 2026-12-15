# Retry only the datasets that needed a passing ridge fallback. Feed the five
# fixed effects directly from memory, without rounding through the CSV log.
options(warn = 2)
source("backend.R")
source("simulation_fit.R")
source("multistart_config.R")
workers <- as.integer(Sys.getenv("RIDGE_WORKERS", "4"))
stopifnot(workers >= 1L, workers <= 16L, bounded)
prior <- read.csv("results/ridge10-fits.csv")
ordinary <- subset(readRDS("build/bounded.rds"), method == "Ordinary")
ridge <- readRDS("build/ridge10.rds")
stopifnot(identical(prior$id, 1:1000), all(prior$seed == 260000L + prior$id),
          length(unique(prior$hash)) == nrow(prior), all(ridge$method == "Corrected"))
for (x in list(ordinary, ridge)) {
  stopifnot(identical(x$id, rep(1:1000, each = 10)), identical(x$start, rep(1:10, 1000)),
            identical(x$seed, prior$seed[x$id]), identical(x$hash, prior$hash[x$id]))
}
eligible <- which(tabulate(ordinary$id[ordinary$passed], 1000) == 0L)
valid <- subset(ridge, passed & id %in% eligible)
valid <- valid[order(valid$id, valid$nll, valid$start), ]
donors <- valid[!duplicated(valid$id), ]
stopifnot(identical(eligible, which(prior$selected != "Ordinary")),
          identical(donors$id, which(prior$selected == "Corrected")),
          identical(donors$start, prior$start[donors$id]), all(donors$nll_rank == 1L))

# The expanded experiment uses every passing ridge start, including near ties.
# Keep the donor rank separate from the ordinary endpoint ranking.
tag <- if (allretry) "allretry" else "retry10"
if (allretry) {
  donors <- valid[order(valid$id, valid$start), ]
  expected <- ifelse(prior$ordinary_passes == 0L, prior$ridge_passes, 0L)
  stopifnot(identical(tabulate(donors$id, 1000), expected))
}
retry <- function(j) {
  d <- donors[j, ]
  y <- simulate_fish(d$seed)$counts
  stopifnot(identical(digest::digest(as.integer(y), algo = "sha256"), d$hash))
  p <- unlist(d[names(truth)], use.names = TRUE)
  # As in the fixed-effect warm start, solve the ordinary inner problem
  # from zero with a new model. The ridge covariance stays with the donor.
  fixed <- fit_sample(y, FALSE, p, min_z = min_z, g_bounds = g_bounds)
  # A separate sensitivity also initializes the 400 log weights. Recreate
  # each corrected fit and require the same full-precision solution.
  rc <- fit_sample(y, TRUE, starts[d$start, ], retain_modes = TRUE,
                   min_z = min_z, g_bounds = g_bounds)
  stopifnot(rc$row$passed, identical(rc$row$nll, d$nll),
            identical(unlist(rc$row[names(truth)]), p), length(rc$modes) == 400L)
  haul <- fit_sample(y, FALSE, p, initial_modes = rc$modes, min_z = min_z, g_bounds = g_bounds)
  data.frame(id = d$id, seed = d$seed, hash = d$hash, donor_start = d$start,
             donor_nll_hex = sprintf("%a", d$nll),
             as.list(setNames(p, paste0("start_", names(p)))),
             mode_start_norm = c(0, sqrt(sum(rc$modes^2))), rbind(fixed, haul))
}
attempts <- parallel::mclapply(seq_len(nrow(donors)), retry, mc.cores = workers, mc.set.seed = FALSE)
stopifnot(all(vapply(attempts, is.data.frame, logical(1))))
for (k in c("attempts", "haul")) {
  rows <- do.call(rbind, lapply(attempts, function(x) x[if (k == "attempts") 1L else 2L, ]))
  stopifnot(identical(rows$id, donors$id), all(rows$method == "Ordinary"),
            all(vapply(names(truth), function(p) identical(rows[[paste0("start_", p)]], donors[[p]]),
                       logical(1))))
  cat("Retry initialization:", k, "\n")
  print(with(rows, table(reason, message, useNA = "ifany")))
  print(with(rows, table(warning_text)))
  print(with(rows, table(error)))
  print(subset(rows, code == 0, c(id, donor_start, passed, gradient, inner_gradient, min_eigen, asymmetry)))
  if (allretry) {
    rows$donor_rank <- donors$nll_rank
    first <- rows[rows$donor_rank == 1L, ]
    if (k == "attempts") {
      previous <- readRDS("build/retry10.rds")
      stopifnot(all(vapply(names(previous), function(p) identical(first[[p]], previous[[p]]),
                           logical(1))))
    }
    # Rows are sorted by donor start, so exact NLL ties favor that order.
    rows$nll_rank <- NA_integer_
    ok <- which(rows$passed)
    if (length(ok)) {
      stopifnot(all(is.finite(rows$nll[ok])))
      rows$nll_rank[ok] <- as.integer(ave(rows$nll[ok], rows$id[ok],
                                         FUN = function(x) rank(x, ties.method = "first")))
    }
    rows$nll_hex <- ifelse(is.na(rows$nll), NA_character_, sprintf("%a", rows$nll))
    print(table(donor_rank = rows$donor_rank, passed = rows$passed))
    print(table(passes = tabulate(rows$id[ok], 1000)[unique(rows$id)]))
  }
  if (k == "attempts") saveRDS(rows, paste0("build/", tag, ".rds"))
  # Save 17 significant digits for exact replay of the five starting values.
  for (p in c(paste0("start_", names(truth)), "nll"))
    rows[[p]] <- ifelse(is.na(rows[[p]]), NA_character_, sprintf("%.17g", rows[[p]]))
  write.csv(rows, paste0("results/", tag, "-", k, ".csv"), row.names = FALSE)
}
