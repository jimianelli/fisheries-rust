# Independent RTMB propagation for SSB and recruitment. Run after reference.R.
options(warn = 2)
.libPaths(c(normalizePath("library"), .libPaths()))
suppressPackageStartupMessages(library(SPoRC))
x <- readRDS("results/inputs.rds")
cat("Recording the RTMB reporting graph\n")
build <- system.time(report <- RTMB::MakeADFun(
  SPoRC:::cmb(SPoRC:::SPoRC_rtmb, x$data), x$par, map = x$map,
  random = NULL, ADreport = TRUE, silent = TRUE
))[["elapsed"]]
cat("Reporting graph ready in", build, "seconds\n")
if (Sys.getenv("SPORC_WAIT") == "1") {
  for (i in 1:900) {
    if (file.exists("results/rtmb-report.rds")) break
    Sys.sleep(2)
  }
}
fit <- readRDS("results/rtmb-fit.rds")
t0 <- proc.time()[["elapsed"]]
values <- report$fn(fit$p)
D <- report$gr(fit$p)
print(table(names(values)))
print(dim(D))
stopifnot(length(values) == 1364L, all(dim(D) == c(1364L,1032L)))
ix <- c(which(names(values) == "log(SSB)"), which(names(values) == "log(Rec)"))
stopifnot(length(ix) == 620)
# Back-transform the reported logs and sum regional derivatives before
# calculating the standard error of each coastwide estimate.
v <- exp(as.numeric(values[ix]))
J <- D[ix,,drop = FALSE] * v
sum_regions <- function(J) rowsum(J, rep(1:62, each = 5), reorder = FALSE)
J <- rbind(J, sum_regions(J[1:310,]), sum_regions(J[311:620,]))
se <- sqrt(colSums(forwardsolve(t(chol(fit$H)), t(J))^2))
stopifnot(all(is.finite(se)), all(se > 0), length(se) == 744)
duration <- proc.time()[["elapsed"]] - t0
saveRDS(list(value = v, se = se, build = build, elapsed = duration), "results/derived.rds")
print(c(seconds = duration, ssb_se_2021 = se[682], rec_se_2021 = se[744]))
