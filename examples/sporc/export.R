# Publish only small, unrounded summaries. No data or compiled library required
# to render the article after this step.
options(warn = 2)
.libPaths(c(normalizePath("library"), .libPaths()))
rust <- readRDS("results/fit.rds")
rtmb <- readRDS("results/rtmb-fit.rds")
rep0 <- readRDS("results/rtmb-report.rds")
ad <- readRDS("results/derived.rds")
speed <- readRDS("results/speed.rds")
archive <- readRDS("results/archive-check.rds")
stopifnot(identical(names(rust$p), names(rtmb$p)), length(rust$p) == 1032,
          rust$threads == rtmb$threads, all(table(speed$warm$engine) == 8L),
          max(abs(c(rep0$SSB,rep0$Rec) - ad$value)) < 1e-6)
reg <- c("BS","AI","WGOA","CGOA","EGOA")
total <- function(x) colSums(matrix(x,nrow=5))
v <- rust$v
ssb <- c(v$ssb, total(v$ssb))
rec <- c(v$rec, total(v$rec))
annual <- data.frame(
  year = c(rep(1960:2021,each=5), 1960:2021), region = c(rep(reg,62), rep("Total",62)),
  ssb = ssb, ssb_se = rust$report_se[c(1:310,699:760)],
  rec = rec, rec_se = rust$report_se[c(311:620,761:822)],
  rtmb_ssb = c(rep0$SSB,total(rep0$SSB)), rtmb_ssb_se = ad$se[c(1:310,621:682)],
  rtmb_rec = c(rep0$Rec,total(rep0$Rec)), rtmb_rec_se = ad$se[c(311:620,683:744)])
movement <- expand.grid(from = reg, to = reg, block = 1:3, stringsAsFactors = FALSE)
movement$probability <- v$movement
movement$se <- rust$report_se[621:695]
movement$rtmb <- as.vector(rep0$Movement[,,1,c(1,7,16),1])
fixed <- data.frame(index = seq_along(rust$p), group = names(rust$p),
                    level = ave(seq_along(rust$p), names(rust$p), FUN = seq_along),
                    rust = unname(rust$p), rust_se = rust$se, rtmb = unname(rtmb$p), rtmb_se = rtmb$se,
                    rust_gradient = v$g, rtmb_gradient = rtmb$v$g)
components <- data.frame(component = names(v$parts), rust = unname(v$parts),
                         rtmb = unname(vapply(rep0[names(v$parts)],sum,numeric(1))))
fixed_nonpeak <- fixed[-1022,]
diffs <- c(nll = abs(v$f - rtmb$v$f),
           component = max(abs(components$rust - components$rtmb)),
           movement = max(abs(movement$probability - movement$rtmb)),
           ssb = max(abs(annual$ssb - annual$rtmb_ssb)), rec = max(abs(annual$rec - annual$rtmb_rec)),
           ssb_se = max(abs(annual$ssb_se - annual$rtmb_ssb_se)),
           rec_se = max(abs(annual$rec_se - annual$rtmb_rec_se)),
           max_se_relative = max(abs(c(annual$ssb_se/annual$rtmb_ssb_se,
                                       annual$rec_se/annual$rtmb_rec_se) - 1)),
           fixed_nonpeak = max(abs(fixed_nonpeak$rust-fixed_nonpeak$rtmb)),
           se_nonpeak = max(abs(fixed_nonpeak$rust_se/fixed_nonpeak$rtmb_se - 1)),
           fixed_peak = abs(fixed$rust[1022]-fixed$rtmb[1022]),
           hessian = max(abs(rust$H-rtmb$H)))
print(diffs, digits = 10)
diagnostics <- function(z, engine) {
  e <- eigen(z$H, symmetric=TRUE, only.values=TRUE)$values
  stopifnot(min(e)>0, min(diag(chol(z$H)))>0, max(abs(z$v$g)) < 1e-4)
  data.frame(engine, nll = z$v$f, gradient = max(abs(z$v$g)), min_eigen = min(e),
             max_eigen = max(e), min_chol = z$pivot, asymmetry = z$asym,
             code = z$nlminb$convergence, message = z$nlminb$message,
             iterations = z$nlminb$iterations, functions = unname(z$nlminb$evaluations[1]),
             gradients = unname(z$nlminb$evaluations[2]), newton = z$newton,
             optim_s = z$optim_s, uncertainty_s = z$uncertainty_s, fit_s = z$elapsed,
             warm_ms = median(speed$warm$ms[speed$warm$engine == engine]))
}
runs <- rbind(diagnostics(rust,"Rust"),diagnostics(rtmb,"RTMB"))
print(runs)
stopifnot(abs(sum(components$rust) - v$f) < 1e-6,
          abs(sum(components$rtmb) - rtmb$v$f) < 1e-6,
          max(diffs[c("nll","component","movement","ssb","rec","fixed_nonpeak")]) < 1e-4,
          max(diffs[c("se_nonpeak","max_se_relative")]) < 0.001,
          all(annual$ssb_se > 0), all(annual$rec_se > 0), all(movement$se > 0),
          max(abs(rowSums(matrix(movement$probability[1:25],5)) - 1)) < 1e-12)
dir.create("results/public", showWarnings = FALSE)
csv <- function(x, k) write.csv(x, file.path("results/public",paste0(k,".csv")),row.names=FALSE)
csv(annual,"annual")
csv(movement,"movement")
csv(fixed,"parameters")
csv(components,"components")
csv(runs,"fits")
csv(speed$warm,"timings")
csv(data.frame(point=rownames(speed$checks),speed$checks),"checkpoints")
csv(read.csv("results/boundary.csv"),"boundary")
version <- function(k) as.character(packageVersion(k))
meta <- list(SPoRC=version("SPoRC"), RTMB=version("RTMB"), TMB=version("TMB"),
             R=R.version.string, platform=R.version$platform, compiler=readLines("results/compiler.txt"),
             workers=rust$threads, build_rtmb=speed$build, build_report=ad$build, report=ad$elapsed,
             differences=as.list(diffs), archive=as.list(archive),
             tagging=data.frame(parameter=c("Early reporting","Late reporting","Dispersion"),
                                estimate=v$tags, se=rust$report_se[696:698]))
jsonlite::write_json(meta,"results/public/metrics.json",auto_unbox=TRUE,pretty=TRUE,digits=15)
