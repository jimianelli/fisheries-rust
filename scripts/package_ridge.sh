#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
target="$PWD/catalog/ridge"
mkdir -p "$target"
cd examples/ridge
export COPYFILE_DISABLE=1
tar -czf "$target/ridge-rust.tar.gz" README.md LICENSE .gitignore lib.rs spectral.rs toy.rs \
  run.sh build.sh reference.R backend.R toy.R run_prior.sh prior.R plot_prior.R fit.R benchmark.R profile.R profiles.R \
  run_simulations.sh simulate.rs simulation_fit.R simulations.R simulation_summary.R check_simulations.R \
  check_fits.R summary_helpers.R fallback_summary.R warm_start.R warm_summary.R sequence_summary.R \
  start_vectors.R multistart_config.R multistart.R multistart_summary.R ridge10_summary.R check_multistart.R positive_example.R \
  retry10.R retry10_summary.R check_retry10.R
cp results/{fits,parameters,modes,checks,timings,derivatives,profiles,toy,toy-fit}.csv \
   results/prior-{observations,modes,profiles,approach}.csv results/theta-prior.png \
   results/sim-{fits,start,convergence,metrics,paired,checks}.csv \
   results/{fallback,sequence}-{fits,metrics,paired}.csv \
   results/multistart-{starts,attempts,fits,path,metrics,paired,checks}.csv \
   results/positive-{attempts,fits,path,metrics,paired,checks,example}.csv \
   results/bounded-{starts,attempts,fits,path,metrics,paired,checks,control-attempts,control-fits}.csv \
   results/ridge10-{attempts,fits,path,metrics,paired,checks}.csv \
   results/allretry-haul-fits.csv results/{retry10,allretry}-{attempts,haul,fits,metrics,paired,checks}.csv \
   results/warm-{fits,convergence,metrics}.csv results/metrics.json "$target/"
