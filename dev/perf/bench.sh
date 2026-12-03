#!/bin/sh
## Runs every scenario of bench.R with a given installed version, one process each, and writes
## the time (s) and the peak memory (maximum resident set size, MB) to
## dev/perf/results/bench_<label>.txt
##
## Usage (from the root of the package): sh dev/perf/bench.sh <library> <label> [scenarios...]
lib=$1; label=$2; shift 2
scenarios=${*:-"bernoulli-SBM_sym-1000 bernoulli-SBM-800 bernoulli-LBM-600x400 poisson-SBM_sym-800 gaussian-SBM_sym-800 bernoulli_covariates-SBM_sym-150 bernoulli_covariates_fast-SBM_sym-300 one-EM-bernoulli-SBM_sym-4000"}
mkdir -p dev/perf/results
out=dev/perf/results/bench_$label.txt
: > $out
for s in $scenarios; do
  res=$(OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -f "%M" Rscript dev/perf/bench.R $lib $s 2>&1 | tail -2 | tr '\n' ' ')
  set -- $res
  printf "%-40s %8s s %8d MB\n" $s $1 $(($2 / 1024)) | tee -a $out
done
