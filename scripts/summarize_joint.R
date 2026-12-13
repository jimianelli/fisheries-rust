# Run from fisheries-rust after the pollock fits and independent checks.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L)
  stop("Supply the two-block fit, its sdreport check, the recruitment-only fit and the centered fit")
both <- readRDS(args[1])
proof <- readRDS(args[2])
previous <- readRDS(args[3])
centered <- readRDS(args[4])
rt <- both$fits$RTMB
rs <- both$fits$Rust
old <- previous$fits$RTMB
trials <- both$all_runs
d <- both$comparisons
stopifnot(identical(unname(tools::sha256sum(args[1])),proof$fit_digest),isTRUE(proof$pd),
          max(as.matrix(proof$results[,-1]))<1e-6,proof$scale_error<1e-10,
          identical(as.numeric(rt$initial_joint),as.numeric(old$initial_joint)),
          identical(rt$start,rs$start),identical(rt$random,rs$random),
          length(rt$random)==122L,length(rt$fit$par)==1083L,
          all(table(names(rt$initial_joint)[rt$random])==61L),
          all(rs$checks$passed),rs$sparse$factorization=="Rust",rs$sparse$derivatives=="graph",
          nrow(trials)==12L,all(table(trials$engine,trials$pair)==1L),
          all(table(both$timings$engine,both$timings$position)==2L),
          all(trials$threads==ifelse(trials$engine=="Rust",8L,1L)),
          all(trials$method==ifelse(trials$engine=="RTMB","difference","ad")),
          min(trials$min_eigen)>0,min(trials$min_chol)>0,
          max(trials$gradient)<1e-6,max(trials$inner_score)<1e-4,
          max(trials$asymmetry[trials$method=="ad"])<1e-6,
          identical(rs$output,both$fits$Rust_1$output),nrow(d)==4L,
          max(d$nll,d$fixed,d$mode,d$logdet,d$gradient)<1e-6,
          max(d$hessian_scaled)<1e-5,max(as.matrix(d[grepl("relative",names(d))]))<1e-6,
          centered$archive_error<1e-7,max(as.matrix(centered$sdreport[,-1]))<1e-6,
          nrow(centered$timings)==2L,all(centered$timings$gradient<1e-4),
          all(centered$timings$inner_score<1e-4),min(centered$timings$min_eigen)>0,
          min(centered$timings$min_chol)>0,length(centered$fits$Rust$mode)==120L,
          length(centered$fits$Rust$fit$par)==1085L)
annual <- function(fit) {
  z <- fit$output
  if (is.null(z$fishing)) {
    j <- which(names(fit$fit$par)=="log_F_devs")
    stopifnot(length(j)==61L)
    f <- exp(fit$fit$par[j])
    z$fishing <- data.frame(year=z$recruitment$year,estimate=f,se=f*z$fixed_se[j])
  }
  stopifnot(all(z$recruitment$year==1964:2024),all(z$fishing$year==z$recruitment$year))
  data.frame(year=z$recruitment$year,recruitment_millions=z$recruitment$estimate,
             recruitment_se_millions=z$recruitment$se,mean_F_per_year=z$fishing$estimate,
             mean_F_se_per_year=z$fishing$se)
}
summary_rows <- function(fit,variant,engine) {
  z <- fit$output$derived
  if (!"fishing" %in% rownames(z)) {
    f <- tail(annual(fit),1)
    z <- rbind(z,fishing=c(f$mean_F_per_year,f$mean_F_se_per_year))
  }
  j <- which(names(fit$fit$par) %in% c("log_q_ats","log_q_avo","log_q_cpue"))
  stopifnot(length(j)==3L)
  data.frame(variant,engine,quantity=c(rownames(z),names(fit$fit$par)[j]),
             estimate=c(z[,"estimate"],fit$fit$par[j]),se=c(z[,"se"],fit$output$fixed_se[j]),
             row.names=NULL)
}
cases <- list(recruitment=previous,both=both,centered=centered)
series <- estimates <- list()
for (variant in names(cases)) for (engine in c("RTMB","Rust")) {
  f <- cases[[variant]]$fits[[engine]]
  series[[length(series)+1L]] <- data.frame(variant,engine,annual(f))
  estimates[[length(estimates)+1L]] <- summary_rows(f,variant,engine)
}
series <- do.call(rbind,series)
estimates <- do.call(rbind,estimates)
stopifnot(nrow(series)==366L,all(table(series$variant,series$engine,series$year)==1L),
          all(is.finite(as.matrix(series[,-(1:2)]))),all(estimates$se>0))
public <- list(versions=as.list(both$versions),platform=both$platform,build_s=both$build_s,
  threads=both$threads,years=both$years,fixed=length(rt$fit$par),random=length(rt$mode),
  sparse=rs$sparse[c("derivatives","graph_nodes","random","lower_nnz","cholesky_nnz",
                     "factorization","symbolic_factorization")],
  initial=rt$fit$trace[1,],joint_nll=rt$joint_nll,logdet=rt$logdet,
  timings=trials,discrepancies=d,serial_checks=both$control_checks,
  sdreport_relative=proof$results,shift_check=proof$shift_check,F_scale_error=proof$scale_error,
  estimates=estimates,centered=list(timings=centered$timings,discrepancies=centered$comparisons,
    archive_error=centered$archive_error,sdreport=centered$sdreport,
    fixed=length(centered$fits$RTMB$fit$par),random=length(centered$fits$RTMB$mode)))
out <- "catalog/pollock-bridge"
jsonlite::write_json(public,file.path(out,"joint.json"),pretty=TRUE,auto_unbox=TRUE,
                     na="null",digits=NA)
write.csv(series,file.path(out,"annual-recruitment-f.csv"),row.names=FALSE)
