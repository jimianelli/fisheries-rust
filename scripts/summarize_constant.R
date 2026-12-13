# Export only the checked common-curve comparison and annual estimates.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) stop("Supply the fit, check, profiles, zero refit and varying-curve fit")
a <- readRDS(args[1])
b <- readRDS(args[2])
p <- readRDS(args[3])
z <- readRDS(args[4])
prev <- readRDS(args[5])
id <- unname(tools::sha256sum(args[1]))
rt <- a$fits$RTMB
rs <- a$fits$Rust
t <- a$timings
d <- a$comparisons
old <- prev$fits$RTMB$search$initial_joint
new <- rt$initial_joint
# In the two-variance search the only changed inputs are fishery selectivity
# increments (removed from the free vector) and the starting age curve.
other <- function(x) x[!names(x) %in% c("sel_coffs_fsh","sel_devs_fsh")]
stopifnot(identical(id,b$fit_digest),identical(id,p$fit_digest),identical(id,z$fit_digest),
          identical(other(new),other(old)),identical(a$years,prev$years),a$sigr==prev$sigr,
          sum(names(old)=="sel_devs_fsh")==a$fixed_increments,a$fixed_increments==708L,
          !any(names(new)=="sel_devs_fsh"),sum(names(new)=="sel_coffs_fsh")==12L,
          a$constant_fishery,a$curve_coefficients==12L,
          identical(rt$start,rs$start),identical(rt$random,rs$random),identical(new,rs$initial_joint),
          length(rt$start)==379L,length(rt$random)==120L,all(rs$checks$passed),
          a$grad_error<1e-6,a$norm_error<1e-7,rs$sparse$factorization=="Rust",
          nrow(t)==8L,nrow(d)==4L,all(table(t$pair,t$engine)==1L),all(table(t$position,t$engine)==2L),
          all(t$method==ifelse(t$engine=="Rust","ad","difference")),
          min(t$min_eigen,t$min_chol)>0,max(t$gradient,t$inner_score)<1e-4,
          all(t$search==0),min(t$var_rec,t$var_F,t$var_F_se,t$var_rec_se)>0,
          max(abs(t$nll-t$nll[1]))<1e-6,max(d$nll,d$fixed,d$mode,d$gradient)<1e-6,
          max(d$hessian_scaled)<1e-5,max(as.matrix(d[grepl("relative",names(d))]))<1e-6,
          b$pd,!b$zero_F,max(b$tape)<1e-6,max(as.matrix(b$results[,-1]))<1e-6,
          max(as.matrix(b$estimates[,-1]))<1e-6,max(as.matrix(b$shape[,-1]))<1e-6,
          max(b$checks$gradient,b$checks$inner_score)<1e-4,min(b$checks$min_fixed_chol,b$checks$min_chol)>0,
          nrow(p$checks)==4L,all(table(p$checks$parameter,p$checks$side)==1L),
          max(p$checks$nll_error)<1e-6,max(p$checks$gradient_error,p$checks$max_gradient)<1e-4,
          max(abs(p$checks$delta_nll-p$checks$cutoff))<1e-5,
          all(p$intervals$lower>0 & p$intervals$lower<p$intervals$estimate &
              p$intervals$estimate<p$intervals$upper),
          max(p$points$max_gradient,p$points$inner_score)<1e-4,min(p$points$min_chol)>0,
          all(p$points$delta_nll>=-1e-7),all(p$points$other_variance>0),
          nrow(z$results)==2L,max(z$results$gradient,z$results$inner)<1e-4,
          min(z$results$min_eigen,z$results$min_chol)>0,all(z$results$increase>0),
          diff(range(z$results$nll))<1e-6,max(z$second_start)<1e-4)
ann <- comp <- est <- list()
for (e in c("RTMB","Rust")) {
  f <- a$fits[[e]]
  o <- f$output
  stopifnot(identical(o$recruitment$year,1964:2024),identical(o$fishing$year,1964:2024),
            all(o$fixed_se>0),all(o$derived[,"se"]>0),
            identical(o$components$term,p$intervals$parameter),
            max(abs(o$components$variance-p$intervals$estimate))<1e-6)
  ann[[e]] <- data.frame(engine=e,year=o$fishing$year,
     mean_F_per_year=o$fishing$estimate,mean_F_se_per_year=o$fishing$se,
     recruitment_millions=o$recruitment$estimate,recruitment_se_millions=o$recruitment$se)
  comp[[e]] <- data.frame(engine=e,o$components)
  est[[e]] <- data.frame(engine=e,quantity=rownames(o$derived),estimate=o$derived[,1],
                          se=o$derived[,2],row.names=NULL)
}
stopifnot(max(abs(as.matrix(ann$RTMB[,-(1:2)])/as.matrix(ann$Rust[,-(1:2)])-1))<1e-6)
combine <- function(x) { a <- do.call(rbind,x); rownames(a) <- NULL; a }
out <- list(years=a$years,versions=as.list(a$versions),platform=a$platform,
   fixed=length(rt$start),random=length(rt$random),sigr=a$sigr,build_s=a$build_s,
   increments=a$fixed_increments,curve_coefficients=a$curve_coefficients,
   requested_threads=a$threads,inner_tol=rt$hessian_info$inner_tol,
   timings=t,comparisons=d,components=combine(comp),estimates=combine(est),
   curves=b$curves,shape=b$shape,sdreport=b$results,sdreport_estimates=b$estimates,
   age5=b$age5,checks=b$checks,normalization_error=a$norm_error,grad_error=a$grad_error,
   joint_nll=rt$joint_nll,logdet=rt$logdet,graph_nodes=rs$sparse$graph_nodes,
   intervals=p$intervals,profile_points=p$points,endpoints=p$checks,level=p$level,
   zero=z$results,second_start=as.list(z$second_start),
   previous=as.numeric(prev$fits$RTMB$fit$objective))
dir <- "catalog/pollock-bridge"
jsonlite::write_json(out,file.path(dir,"constant.json"),pretty=TRUE,auto_unbox=TRUE,
                     digits=NA,na="null",rownames=FALSE)
write.csv(combine(ann),file.path(dir,"constant-annual.csv"),row.names=FALSE)
write.csv(b$curves,file.path(dir,"constant-curve.csv"),row.names=FALSE)
print(out$intervals)
print(out$zero)
print(aggregate(cbind(setup,optimize,hessian,outputs,total)~engine,t,median))
cat("PASS: matched starts, all fitted objects, profiles and variance boundary checks\n")
