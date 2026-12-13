# Export only the numerical summaries needed for the public article.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L)
  stop("Supply the estimated fit, sdreport check, profiles, and previous centered fit")
a <- readRDS(args[1])
check <- readRDS(args[2])
p <- readRDS(args[3])
before <- readRDS(args[4])
id <- unname(tools::sha256sum(args[1]))
t <- a$timings
cmp <- a$comparisons
rt <- a$fits$RTMB
rs <- a$fits$Rust
stopifnot(identical(check$fit_digest,id),identical(p$fit_digest,id),check$pd,check$zero_F,
          a$norm_error<1e-7,a$grad_error<1e-6,a$sigr==1,
          identical(rt$search$start,rs$search$start),
          identical(rt$search$initial_joint,rs$search$initial_joint),
          identical(head(rt$search$initial_joint,-2L),before$fits$RTMB$initial_joint),
          length(rt$search$start)==1087L,length(rt$search$random)==120L,
          length(rt$start)==1086L,length(rt$random)==60L,
          all(rs$checks$passed),all(rs$search$checks$passed),
          all(table(t$pair,t$engine)==1L),nrow(t)==8L,all(table(t$position,t$engine)==2L),
          all(t$method==ifelse(t$engine=="Rust","ad","difference")),
          all(t$threads==ifelse(t$engine=="Rust",8L,1L)),all(t$search>0),all(t$var_F==0),
          all(t$gradient<1e-6),all(t$inner_score<1e-4),min(t$min_eigen,t$min_chol)>0,
          max(abs(t$nll-t$nll[1]))<1e-7,all(t$total>=t$search+t$hessian),
          max(cmp$nll,cmp$fixed,cmp$mode,cmp$gradient)<1e-6,max(cmp$hessian_scaled)<1e-5,
          max(as.matrix(cmp[grepl("relative",names(cmp))]))<1e-6,
          max(as.matrix(check$results[,-1]))<1e-6,max(as.matrix(check$estimates[,-1]))<1e-6,
          max(check$tape)<1e-6,all(p$points$max_gradient<1e-4),min(p$points$min_chol)>0,
          max(p$points$inner_score)<1e-4,all(p$points$delta_nll>=-1e-7),nrow(p$checks)==3L,
          max(abs(p$checks$delta_nll-p$checks$cutoff))<1e-5,max(p$checks$nll_error)<1e-6,
          max(p$checks$gradient_error,p$checks$max_gradient)<1e-4,
          all(p$intervals$estimate>=p$intervals$lower),all(p$intervals$upper>p$intervals$estimate),
          identical(check$age5$year,1964:2024),all(check$age5$age5_F_se>0))
annual <- components <- estimates <- list()
for (e in c("RTMB","Rust")) {
  f <- a$fits[[e]]
  z <- f$output
  stopifnot(identical(z$recruitment$year,1964:2024),identical(z$fishing$year,1964:2024),
            length(unique(z$fishing$estimate))==1L,length(unique(z$fishing$se))==1L,
            tail(f$search$fit$trace$var_F,1)<1e-6,f$fit$objective<f$search$fit$objective,
            all(z$fixed_se>0),nrow(z$components)==1L,z$components$term=="log_var_rec")
  annual[[e]] <- data.frame(engine=e,year=z$recruitment$year,
    recruitment_millions=z$recruitment$estimate,recruitment_se_millions=z$recruitment$se,
    mean_F_per_year=z$fishing$estimate,mean_F_se_per_year=z$fishing$se)
  rec <- z$components
  zero <- data.frame(term="log_var_F",log_variance=NA_real_,log_variance_se=NA_real_,
                  variance=0,variance_se=NA_real_,sd=0,sd_se=NA_real_,
                  annual_variance=0,annual_variance_se=NA_real_)
  components[[e]] <- data.frame(engine=e,rbind(rec,zero))
  x <- z$derived
  estimates[[e]] <- data.frame(engine=e,quantity=rownames(x),estimate=x[,1],se=x[,2],
                                row.names=NULL)
}
annual <- do.call(rbind,annual)
stopifnot(all(is.finite(as.matrix(annual[,-1]))),nrow(annual)==122L,
          max(abs(as.matrix(annual[1:61,-(1:2)])/as.matrix(annual[62:122,-(1:2)])-1))<1e-6)
public <- list(years=a$years,platform=a$platform,versions=as.list(a$versions),
  build_s=a$build_s,threads=a$threads,sigr=a$sigr,
  normalized_offset=a$normalized_offset,norm_error=a$norm_error,grad_error=a$grad_error,
  old_normalized_nll=as.numeric(before$fits$RTMB$fit$objective)+a$normalized_offset,
  timings=t,comparisons=cmp,sdreport=check$results,sdreport_estimates=check$estimates,
  penalty_check=as.data.frame(check$tape),components=do.call(rbind,components),
  cross=check$cross,inner_tol=rt$hessian_info$inner_tol,
  estimates=do.call(rbind,estimates),age5_rtmb=check$age5,
  intervals=p$intervals,profile_points=p$points,endpoint_checks=p$checks,level=p$level,
  search_fixed=length(rt$search$start),search_random=length(rt$search$random),
  fixed=length(rt$start),random=length(rt$random),joint_nll=rt$joint_nll,logdet=rt$logdet,
  search_end=tail(rt$search$fit$trace,1),search_nodes=rs$search$sparse$graph_nodes,
  boundary_nodes=rs$sparse$graph_nodes)
out <- "catalog/pollock-bridge"
jsonlite::write_json(public,file.path(out,"variances.json"),pretty=TRUE,auto_unbox=TRUE,
                     na="null",digits=NA)
write.csv(annual,file.path(out,"estimated-annual.csv"),row.names=FALSE)
print(public$components)
print(public$intervals)
print(aggregate(cbind(search,hessian,total)~engine,t,median))
cat("PASS: matched fit, independent check and profile result files.\n")
