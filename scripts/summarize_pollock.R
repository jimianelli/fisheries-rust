# Run from the catalog repository with the paired fit produced by fit-pm.R.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Supply the path to the paired pollock fit RDS")
run <- readRDS(args[1])
rust <- run$fits$Rust
reference <- run$fits$RTMB
stopifnot(identical(rust$start, reference$start),
          identical(rust$archived, reference$archived),
          rust$coverage$supported, all(vapply(rust$validation, function(x) all(x$passed), logical(1))),
          min(run$timings$min_eigen)>0, max(run$timings$gradient)<1e-4,
          all(table(run$timings$engine,run$timings$position)==2L))
estimates <- do.call(rbind, lapply(c("RTMB","Rust"), function(engine) {
  derived <- run$fits[[engine]]$derived
  data.frame(engine, quantity=rownames(derived), estimate=derived[,"estimate"], se=derived[,"se"],
             row.names=NULL)
}))
summary_data <- list(
  versions=as.list(run$versions), platform=run$platform, build_s=run$build_s,
  years=run$years, ages=run$ages, parameters=length(rust$fit$par),
  nodes=rust$coverage$n_nodes, powers=sum(subset(rust$coverage$operators,op=="PowOp")$count),
  admb_report_nll=run$admb_report_nll, initial=as.list(rust$anchor),
  archived_errors_pct=as.list(run$archive_percent_difference),
  refits=run$timings, estimates=estimates, discrepancies=run$comparisons
)
jsonlite::write_json(summary_data,"catalog/pollock-bridge/benchmark.json",
                     pretty=TRUE, auto_unbox=TRUE, digits=NA)
