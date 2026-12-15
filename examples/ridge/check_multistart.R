# At the four largest squared growth errors, evaluate the selected parameters
# in RTMB independently. The same ordinary or corrected objective is used
# as in the selected fit. This is a diagnostic and never changes the selection.
options(warn = 2)
source("reference.R")
source("backend.R")
source("simulation_fit.R")
source("fit.R")
decisions <- read.csv("results/multistart-fits.csv")
extremes <- head(order(abs(decisions$g - truth[["g"]]), decreasing = TRUE, na.last = NA), 4)
reference <- readRDS("build/sim-fits.rds")
attempts <- readRDS("build/multistart.rds")
checks <- list()
for (i in extremes) {
  row <- decisions[i, ]
  observed$N <- simulate_fish(row$seed)$counts
  rc <- row$selected == "Corrected"
  fit <- if (rc) subset(reference, id == i & method == "Corrected" & start_factor == 1.4) else
    subset(attempts, id == i & nll_rank == 1)
  stopifnot(nrow(fit) == 1, fit$passed, fit$hash == row$hash,
            identical(row$hash, digest::digest(as.integer(observed$N), algo = "sha256")))
  p <- unlist(fit[names(truth)], use.names = TRUE)
  rust <- rust_model(rc, observed$N)
  rtmb <- make_model("RTMB", rc)
  value <- as.numeric(rtmb$fn(p))
  g <- as.numeric(rtmb$gr(p))
  z <- rust$evaluate(p, TRUE)
  h <- hessian(rtmb, p)
  se <- sqrt(diag(chol2inv(chol(h$H))))
  checks[[length(checks)+1]] <- data.frame(
    id = i, selected = row$selected, nll = value, max_gradient = max(abs(g)),
    min_eigen = h$minimum, asymmetry = h$asym,
    nll_gap = max(abs(value - c(fit$nll, z$out[1]))),
    gradient_gap = max(abs(g - z$out[2:6])),
    score_norm_gap = abs(max(abs(g)) - fit$gradient),
    se_gap = max(abs(se - unlist(fit[paste0("se_", names(truth))]))))
}
checks <- do.call(rbind, checks)
print(checks)
stopifnot(nrow(checks) == 4, all(checks$nll_gap < 1e-7), all(checks$gradient_gap < 1e-6),
          all(checks$score_norm_gap < 1e-6), all(checks$se_gap < 1e-5),
          all(checks$max_gradient < 1e-4), all(checks$min_eigen > 0), all(checks$asymmetry < 1e-3))
write.csv(checks, "results/multistart-checks.csv", row.names = FALSE)
