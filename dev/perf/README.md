# Performance work: non-regression and timings

Tools used to optimize blockmodels (speed and memory) while checking that the results do not
change, up to the precision of the algorithm.

## Non-regression harness

`cases.R` defines 44 small cases: every model (`bernoulli`, `poisson`, `gaussian`, with edge
covariates, multiplex, multivariate), every membership (`SBM`, `SBM_sym`, `LBM`), with and
without missing values and node covariates. For each case, `run.R` stores:

- **em**: one EM (`dispatcher()`) from a fixed noisy initialization with the true number of
  blocks, and one "quality" call (a single M step, used to screen initializations);
- **estimate**: the whole exploration (`$estimate()`, Q up to 5).

`compare.R` compares two runs: objective, posterior probabilities and parameters of the EM;
ICL at each number of blocks, selected number of blocks and ARI of the clusterings of the
exploration. The harness is deterministic: two runs of the same version are identical.

```sh
R CMD INSTALL --preclean -l <lib> .        # optimized build (-O2), see below
OPENBLAS_NUM_THREADS=1 Rscript dev/perf/run.R <lib> <label> 16
Rscript dev/perf/compare.R <reference label> <label>
```

## Timings

`bench.R` runs a few larger fits, one per R process, and `bench.sh` reports the time and the
peak memory (maximum resident set size) of each:

```sh
sh dev/perf/bench.sh <lib> <label> [scenarios...]
```

Results go to `dev/perf/results/` (not tracked).

## Measuring compiled code

Never time a build from `devtools::load_all()`: it compiles without optimization (`-O0`).
`R CMD INSTALL` reuses the `.o` files left in `src/`: always install with `--preclean` and check
that `-O2` appears in the compile lines. Compare versions built the same way, with
`OPENBLAS_NUM_THREADS=1` (the BLAS threads otherwise compete with the forked workers).
