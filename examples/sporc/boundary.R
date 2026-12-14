# Conditional sensitivity only. Hold all 1,031 other estimates fixed.
source("backend.R")
.libPaths(c("library", .libPaths()))
x <- readRDS("results/inputs.rds")
fit <- readRDS("results/fit.rds")

# Vignette map dimensions are region, coefficient, time block, sex and fleet.
k <- "ln_fish_fixed_sel_pars"
map <- array(as.integer(x$map[[k]]), dim(x$par[[k]]))
idx <- which(names(fit$p) == k)
peak <- idx[map[1, 1, 1, 1, 2]]
delta <- idx[map[1, 2, 1, 1, 2]]
stopifnot(peak == 1022L, delta == 1023L, all(map[, 1, 1, 1, 2] == 6L),
          all(map[, 2, 1, , 2] == 7L), all(map[, 1, 1, 2, 2] == 8L),
          all(x$data$fish_sel_blocks[, , 2] == 1), all(x$data$fish_sel_model[, , 2] == 1),
          all(x$data$cont_tv_fish_sel[, 2] == 0), identical(x$data$ages, 1:30))

# The upstream gamma curve uses age indices 1:30 (actual ages 2:31+).
curve_at <- function(p) {
  SPoRC:::Get_Selex(Selex_Model = 1, TimeVary_Model = 0,
                    ln_Pars = p[c(peak, delta)], Bin = x$data$ages)
}
reference <- curve_at(fit$p)
stopifnot(all(diff(reference) < 0))
out <- do.call(rbind, lapply(c(-4, -2, 0, 2, 4), function(offset) {
  p <- fit$p
  p[peak] <- p[peak] + offset
  value <- evaluate(p)
  curve <- curve_at(p)
  stopifnot(all(is.finite(curve)), all(diff(curve) < 0))
  data.frame(log_shift = offset, log_peak = unname(p[peak]), peak_bin = unname(exp(p[peak])),
             nll = value$f, delta_nll = value$f - fit$v$f, log_peak_gradient = value$g[peak],
             sel_age_2 = curve[1], sel_age_31_plus = curve[30],
             max_abs_sel_change = max(abs(curve - reference)),
             ssb_2021_kt = sum(tail(value$ssb, 5)), rec_2021_million = sum(tail(value$rec, 5)))
}))
stopifnot(abs(out$delta_nll[out$log_shift == 0]) < 1e-8,
          all(abs(out$rec_2021_million - exp(fit$p[1])) < 1e-9))
write.csv(out, "results/boundary.csv", row.names = FALSE)
print(out, digits = 10)
