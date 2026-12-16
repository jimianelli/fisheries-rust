# Observation SD on the horizontal axis. No penalty on log(theta) or theta^2.
options(warn = 2)
suppressPackageStartupMessages(library(RTMB))
dyn.load("build/ridge.so")
source("toy.R")
run_toy("build")
dir.create("results", showWarnings = FALSE)
set.seed(1)
x <- 1+rnorm(4)
critical <- sqrt(2*sum(x))
native <- function(t,rc=FALSE)
  .C("ridge_toy", x, as.double(t), as.integer(rc), out=double(2))$out
# Exact integral over both signs of u evaluated by adaptive quadrature.
# Factor out the likelihood at mean(x) to avoid underflow near theta=0.
n <- length(x)
m <- mean(x)
sse <- sum((x-m)^2)
exact <- function(t) {
  v <- integrate(function(u) dnorm(u)*exp(-0.5*n*((u*u-m)/t)^2),
                 0,Inf,rel.tol=1e-11,abs.tol=1e-15,subdivisions=600L)
  stopifnot(v$message=="OK",v$value>0,v$abs.error/v$value<1e-8)
  n*log(t*sqrt(2*pi))+sse/(2*t*t)-log(2*v$value)
}
# Check the quadrature independently at the critical point, where the
# quadratic term cancels, leaving a pure quartic integral.
quartic <- n*log(critical*sqrt(2*pi))+sum(x^2)/(2*critical^2) -
  log(gamma(0.25)/(2*sqrt(2*pi))*(2*critical^2/n)^0.25)
stopifnot(abs(exact(critical)-quartic)<1e-10)
old <- subset(read.csv("build/toy.csv"),method=="Ordinary")
stopifnot(nrow(old)==243L,abs(min(abs(old$theta-critical))-.001)<1e-10)
offset <- 10^seq(-1,-10,by=-.125)
grid <- sort(unique(c(old$theta,exp(seq(log(.4),log(10),length.out=451)),
                      critical-offset,critical+offset)))
curves <- data.frame(theta=grid,ordinary=sapply(grid,function(t) native(t)[1]),
                     corrected=sapply(grid,function(t) native(t,TRUE)[1]),
                     exact=sapply(grid,exact))
priors <- data.frame(label=c("None","Half-t","Half-Cauchy","Tight half-t"),
                     df=c(0,3,1,3),scale=c(Inf,2.5,2.5,.5))
# Up to a constant, centered at zero for comparing the shape of penalties.
penalty <- function(t,df,A) if(df==0) 0*t else (df+1)/2*log1p(t^2/(df*A^2))
dpen <- function(t,df,A) if(df==0) 0*t else (df+1)*t/(df*A^2+t^2)
modes <- list()
for(i in seq_len(nrow(priors))) {
  df <- priors$df[i]
  A <- priors$scale[i]
  key <- priors$label[i]
  pen <- function(t) penalty(t,df,A)
  if(df>0) stopifnot(max(abs(pen(grid)+dt(grid/A,df,log=TRUE)-dt(0,df,log=TRUE))) < 1e-10)
  for(method in c("Corrected","Exact")) {
    fun <- if(method=="Corrected") function(t) native(t,TRUE)[1]+pen(t) else
      function(t) exact(t)+pen(t)
    gr <- if(method=="Corrected") function(t) native(t,TRUE)[2]+dpen(t,df,A) else
      function(t) (fun(t+1e-5)-fun(t-1e-5))/2e-5
    opt <- optim(1,fun,method="Brent",lower=.4,upper=10,control=list(reltol=1e-12))
    estimate <- opt$par
    curvature <- as.numeric(optimHess(estimate,fun,gr))
    score <- abs(gr(estimate))
    stopifnot(opt$convergence==0L,score<1e-4,curvature>0,estimate>.4,estimate<10,
              opt$value<=min(curves[[tolower(method)]]+pen(grid))+1e-9)
    modes[[length(modes)+1L]] <- data.frame(prior=key,df,scale=A,method,estimate,
        nlp=opt$value,gradient=score,hessian=curvature,code=opt$convergence,
        grid_ordinary=old$theta[which.min(old$rust+pen(old$theta))],
        penalty_at_critical=pen(critical))
  }
}
modes <- do.call(rbind,modes)
approach <- data.frame(distance=10^-(2:10),side="right")
approach$theta <- critical+approach$distance
approach$ordinary <- sapply(approach$theta,function(t)native(t)[1])
P <- penalty(approach$theta,3,2.5)
approach$ordinary_prior <- approach$ordinary+P
approach$tight_prior <- approach$ordinary+penalty(approach$theta,3,.5)
approach$corrected_prior <- sapply(approach$theta,function(t)native(t,TRUE)[1])+P
approach$exact_prior <- sapply(approach$theta,exact)+P
stopifnot(all(diff(approach$ordinary_prior)< -1),all(diff(approach$tight_prior)< -1),
          is.finite(exact(critical)),is.finite(native(critical,TRUE)[1]))
curves$penalty <- penalty(curves$theta,3,2.5)
write.csv(approach,"results/prior-approach.csv",row.names=FALSE)
write.csv(curves,"results/prior-profiles.csv",row.names=FALSE)
write.csv(modes,"results/prior-modes.csv",row.names=FALSE)
write.csv(data.frame(x=x),"results/prior-observations.csv",row.names=FALSE)
cat(sprintf("Critical SD %.12f; exact NLL %.12f; quartic check %.12f\n",critical,exact(critical),quartic))
print(modes,digits=9)
print(approach,digits=7)
