# Export checked summaries of two centered Laplace comparisons. Run from the site root.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
path <- function(tag) file.path(args[1],paste0("pm-",tag,".rds"))
read <- function(tag) readRDS(path(tag))
digest <- function(tag) unname(tools::sha256sum(path(tag)))
common <- read("constant")
nest <- read("blocks-nesting")
p <- read("blocks-profiles")
z <- read("blocks-zero")
stopifnot(identical(nest$digests,digest(c("constant","split","blocks"))),
          all(nest$checks$blocks==c(2,5)),max(nest$checks$embedded_error,nest$checks$nll_error)<1e-6,
          max(nest$checks$gradient,nest$checks$shared_gradient,nest$checks$fixed_error)<1e-4,
          identical(p$fit_digest,digest("blocks")),p$inner_tol==1e-11,identical(z$fit_digest,digest("blocks")),
          all(p$intervals$lower>0 & p$intervals$lower<p$intervals$estimate &
                p$intervals$estimate<p$intervals$upper),
          nrow(p$checks)==4L,all(table(p$checks$parameter,p$checks$side)==1L),
          max(p$checks$nll_error)<1e-6,max(p$checks$max_gradient,p$checks$gradient_error)<1e-4,
          max(abs(p$checks$delta_nll-p$checks$cutoff))<1e-5,
          min(p$points$min_chol,p$points$other_variance)>0,min(p$points$delta_nll)> -1e-7,
          max(p$points$max_gradient,p$points$inner_score)<1e-4,
          nrow(z$results)==2L,min(z$results$min_eigen,z$results$min_chol,z$results$increase)>0,
          max(z$results$gradient,z$results$inner,z$second_start)<1e-4,
          diff(range(z$results$nll))<1e-6)
combine <- function(x) { d <- do.call(rbind,x); rownames(d) <- NULL; d }
other <- function(x) x[!names(x) %in% c("sel_devs_fsh","sel_coffs_fsh")]
summarize_fit <- function(tag,starts,rounds) {
  a <- read(tag)
  b <- read(paste0(tag,"-check"))
  t <- a$timings
  d <- a$comparisons
  rt <- a$fits$RTMB
  rs <- a$fits$Rust
  n <- length(starts)
  changes <- 12L*(n-1L)
  stopifnot(identical(b$fit_digest,digest(tag)),identical(a$block_starts,starts),
            all(a$block_rows==starts[-1]-1965L),a$fixed_increments==708L-changes,
            a$curve_coefficients==12L,sum(names(rt$start)=="sel_devs_fsh")==changes,
            sum(names(rt$start)=="sel_coffs_fsh")==12L,
            identical(other(rt$initial_joint),other(common$fits$RTMB$initial_joint)),
            identical(a$years,common$years),a$sigr==common$sigr,
            identical(rt$start,rs$start),identical(rt$random,rs$random),
            identical(rt$initial_joint,rs$initial_joint),length(rt$start)==379L+changes,
            length(rt$random)==120L,all(rs$checks$passed),rs$sparse$factorization=="Rust",
            a$grad_error<1e-6,a$norm_error<1e-7,nrow(t)==2L*rounds,nrow(d)==rounds,
            all(table(t$pair,t$engine)==1L),all(table(t$position,t$engine)==rounds/2),
            all(t$method==ifelse(t$engine=="Rust","ad","difference")),all(t$search==0),
            max(t$gradient,t$inner_score)<1e-4,min(t$min_eigen,t$min_chol)>0,
            min(t$var_rec,t$var_F,t$var_rec_se,t$var_F_se)>0,
            max(abs(t$nll-t$nll[1]),d$nll,d$fixed,d$mode,d$gradient)<1e-6,
            max(d$hessian_scaled)<1e-5,max(as.matrix(d[grepl("relative",names(d))]))<1e-6,
            b$pd,!b$zero_F,max(b$tape)<1e-6,max(as.matrix(b$results[,-1]))<1e-6,
            max(as.matrix(b$estimates[,-1]))<1e-6,max(as.matrix(b$shape[,-1]))<1e-6,
            max(b$checks$gradient,b$checks$inner_score)<1e-4,
            min(b$checks$min_fixed_chol,b$checks$min_chol)>0,
            nrow(b$curves)==30L*n,all(table(b$curves$start,b$curves$engine)==15L))
  if (tag=="blocks") stopifnot(max(abs(z$results$nll-t$nll[1]-z$results$increase))<1e-6,
    identical(rt$output$components$term,p$intervals$parameter),
    max(abs(rt$output$components$variance-p$intervals$estimate))<1e-7)
  ann <- comp <- est <- fixed <- list()
  for (e in c("RTMB","Rust")) {
    o <- a$fits[[e]]$output
    stopifnot(identical(o$recruitment$year,1964:2024),identical(o$fishing$year,1964:2024),
              all(o$fixed_se>0),all(o$derived[,"se"]>0))
    ann[[e]] <- data.frame(blocks=n,engine=e,year=o$fishing$year,
       start=starts[findInterval(o$fishing$year,starts)],
       mean_F_per_year=o$fishing$estimate,mean_F_se_per_year=o$fishing$se,
       recruitment_millions=o$recruitment$estimate,recruitment_se_millions=o$recruitment$se)
    comp[[e]] <- data.frame(engine=e,o$components)
    est[[e]] <- data.frame(engine=e,quantity=rownames(o$derived),estimate=o$derived[,1],
                            se=o$derived[,2],row.names=NULL)
    x <- a$fits[[e]]$fit$par
    stopifnot(identical(names(x),names(o$fixed_se)))
    fixed[[e]] <- data.frame(blocks=n,engine=e,parameter=names(x),
       index=ave(seq_along(x),names(x),FUN=seq_along),estimate=as.numeric(x),
       se=as.numeric(o$fixed_se),row.names=NULL)
  }
  stopifnot(max(abs(as.matrix(ann$RTMB[,5:8])/as.matrix(ann$Rust[,5:8])-1))<1e-6)
  print(aggregate(cbind(setup,optimize,hessian,checks,outputs,total)~engine,t,median))
  print(rt$output$components,digits=10)
  print(rt$output$derived,digits=10)
  list(summary=list(years=a$years,starts=starts,rows=a$block_rows,
       versions=as.list(a$versions),platform=a$platform,
       fixed=length(rt$start),random=length(rt$random),sigr=a$sigr,build_s=a$build_s,
       fixed_increments=a$fixed_increments,requested_threads=a$threads,
       inner_tol=rt$hessian_info$inner_tol,timings=t,comparisons=d,
       components=combine(comp),estimates=combine(est),shape=b$shape,
       sdreport=b$results,sdreport_estimates=b$estimates,checks=b$checks,
       normalization_error=a$norm_error,grad_error=a$grad_error,
       joint_nll=rt$joint_nll,logdet=rt$logdet,graph_nodes=rs$sparse$graph_nodes),
       annual=combine(ann),curves=data.frame(blocks=n,b$curves),fixed=combine(fixed))
}
five <- summarize_fit("blocks",c(1964L,1980L,1991L,2000L,2011L),4L)
two <- summarize_fit("split",c(1964L,1991L),2L)
out <- list(five=five$summary,two=two$summary,nesting=nest$checks,
            intervals=p$intervals,profile_points=p$points,endpoints=p$checks,level=p$level,
            profile_inner_tol=p$inner_tol,
            zero=z$results,second_start=as.list(z$second_start),common_nll=common$timings$nll[1])
dir <- "catalog/pollock-bridge"
jsonlite::write_json(out,file.path(dir,"blocks.json"),pretty=TRUE,auto_unbox=TRUE,
                     digits=NA,na="null",rownames=FALSE)
write.csv(rbind(two$annual,five$annual),file.path(dir,"blocks-annual.csv"),row.names=FALSE)
write.csv(rbind(two$curves,five$curves),file.path(dir,"blocks-curves.csv"),row.names=FALSE)
write.csv(rbind(two$fixed,five$fixed),file.path(dir,"blocks-fixed.csv"),row.names=FALSE)
print(out$intervals)
print(out$zero)
print(out$nesting)
cat("PASS: matched fits and starts, uncertainty, variance profiles and exact zero refits\n")
