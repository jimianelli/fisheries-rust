options(warn = 2)
source("reference.R")
source("backend.R")
source("fit.R")
source("profile.R")
dir.create("results", showWarnings = FALSE)
profiles <- list()
for (rc in c(TRUE, FALSE)) {
  for (engine in c("RTMB", "Rust")) {
    fit <- fit_one(engine, rc, 0)
    time <- system.time(p <- profile_fish(fit$obj, fit, engine, rc))
    cat(engine, p$method[1], "profile, seconds", time[["elapsed"]], "\n")
    print(table(p$code, useNA = "always"))
    print(range(p$gradient))
    print(table(p$error))
    stopifnot(nrow(p) == 81L, !anyDuplicated(p$g))
    if (rc) stopifnot(all(p$gradient < 1e-4), all(p$min_eigen > 0),
                      all(p$error == ""), all(is.finite(p$nll)))
    profiles[[length(profiles) + 1L]] <- p
  }
}
stopifnot(identical(profiles[[1]]$g, profiles[[2]]$g),
          max(abs(profiles[[1]]$nll - profiles[[2]]$nll)) < 1e-6)
write.csv(do.call(rbind, profiles), "results/profiles.csv", row.names = FALSE)
