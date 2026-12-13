# Run from the catalog repository after the two pollock benchmarks.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Supply the Laplace and original fixed-effect fit RDS paths")
run <- readRDS(args[1])
original <- readRDS(args[2])
rust <- run$fits$Rust
ref <- run$fits$RTMB
fixed <- original$fits$RTMB
r <- which(names(fixed$fit$par)=="log_rec_devs")
years <- seq.int(run$years[1],run$years[2])
stopifnot(identical(unname(as.integer(ref$random)),as.integer(r)),
          identical(as.numeric(ref$initial_joint),as.numeric(fixed$archived)),
          identical(names(ref$fit$par),names(fixed$fit$par)[-r]),
          identical(rust$start,ref$start), identical(rust$random,ref$random),
          nrow(rust$checks)>0,all(rust$checks$passed),rust$sparse$factorization=="Rust",
          rust$sparse$derivatives=="graph",length(r)==61L,run$sigr==1,
          min(run$timings$min_eigen)>0,min(run$timings$min_chol)>0,
          max(run$timings$gradient)<1e-6,max(run$timings$inner_score)<1e-4,
          max(run$comparisons$hessian_scaled)<1e-5,
          max(original$timings$gradient)<1e-4,min(original$timings$min_eigen)>0)
annual <- data.frame(year=years, fixed=exp(fixed$fit$par[r]),
                     fixed_se=exp(fixed$fit$par[r])*fixed$se[r])
estimates <- lapply(c("RTMB","Rust"),function(engine) {
  f <- run$fits[[engine]]
  d <- f$output$derived
  k <- which(names(f$fit$par) %in% c("log_q_ats","log_q_avo","log_q_cpue"))
  stopifnot(length(k)==3L,all(f$output$recruitment$year==years),
            all(abs(exp(f$mode)-f$output$recruitment$estimate)<1e-7))
  data.frame(engine,quantity=c(rownames(d),names(f$fit$par)[k]),
             estimate=c(d[,"estimate"],f$fit$par[k]),se=c(d[,"se"],f$output$fixed_se[k]),
             row.names=NULL)
})
for (engine in c("RTMB","Rust")) {
  x <- run$fits[[engine]]$output$recruitment
  annual[[engine]] <- x$estimate
  annual[[paste0(engine,"_se")]] <- x$se
}
summary_data <- list(
  versions=as.list(run$versions), platform=run$platform, build_s=run$build_s,
  years=run$years, fixed_parameters=length(ref$fit$par), random_effects=length(r),
  sigr=run$sigr, initial=ref$fit$trace[1,],
  sparse=rust$sparse[c("derivatives","graph_nodes","random","lower_nnz","cholesky_nnz",
                       "factorization","symbolic_factorization","solver")],
  joint_nll=ref$joint_nll, logdet=ref$logdet, refits=run$timings,
  discrepancies=run$comparisons, estimates=do.call(rbind,estimates),
  recruitment_units="millions of age-1 fish", recruitment=annual
)
jsonlite::write_json(summary_data,"catalog/pollock-bridge/recruitment.json",
                     pretty=TRUE,auto_unbox=TRUE,digits=NA)
