## Timings of a few larger fits, one scenario per R process so that its peak memory (maximum
## resident set size) can be measured. Called by bench.sh.
##
## Usage: Rscript dev/perf/bench.R <library of the installed version> <scenario>

args <- commandArgs(TRUE)
suppressMessages(library(blockmodels, lib.loc = args[1]))
ns <- asNamespace("blockmodels")
scenario <- args[2]

## misfit: rows and columns in different blocks (an SBM does not fit)
sbm_data <- function(law, n1, n2 = n1, Q = 4, sym = TRUE, density = c(.25, .05), misfit = FALSE) {
  set.seed(1)
  z1 <- sample(Q, n1, TRUE); z2 <- if (n2 == n1 && !misfit) z1 else sample(Q, n2, TRUE)
  P <- matrix(density[2], Q, Q); diag(P) <- density[1]
  M <- switch(law,
    bernoulli = matrix(rbinom(n1 * n2, 1, P[z1, z2]), n1),
    poisson   = matrix(rpois(n1 * n2, 10 * P[z1, z2]), n1),
    gaussian  = matrix(rnorm(n1 * n2, 4 * P[z1, z2]), n1))
  if (sym) { M[lower.tri(M)] <- t(M)[lower.tri(M)]; diag(M) <- 0 }
  list(M = M, z1 = z1, z2 = z2)
}
estimate <- function(m) system.time(m$estimate())[["elapsed"]]
opts <- list(verbosity = 0, plotting = "", ncores = 1)

t <- switch(scenario,
  "bernoulli-SBM_sym-1000" = { d <- sbm_data("bernoulli", 1000)
    estimate(do.call(BM_bernoulli, c(list("SBM_sym", d$M), opts))) },
  "bernoulli-SBM_sym-2000" = { d <- sbm_data("bernoulli", 2000)
    estimate(do.call(BM_bernoulli, c(list("SBM_sym", d$M), opts))) },
  "bernoulli-SBM-800" = { d <- sbm_data("bernoulli", 800, sym = FALSE)
    estimate(do.call(BM_bernoulli, c(list("SBM", d$M), opts))) },
  "bernoulli-SBM-misfit-800" = { d <- sbm_data("bernoulli", 800, sym = FALSE, misfit = TRUE)
    estimate(do.call(BM_bernoulli, c(list("SBM", d$M), opts))) },
  "bernoulli-LBM-600x400" = { d <- sbm_data("bernoulli", 600, 400, sym = FALSE)
    estimate(do.call(BM_bernoulli, c(list("LBM", d$M), opts))) },
  "poisson-SBM_sym-800" = { d <- sbm_data("poisson", 800)
    estimate(do.call(BM_poisson, c(list("SBM_sym", d$M), opts))) },
  "gaussian-SBM_sym-800" = { d <- sbm_data("gaussian", 800)
    estimate(do.call(BM_gaussian, c(list("SBM_sym", d$M), opts))) },
  "bernoulli_covariates-SBM_sym-150" = { d <- sbm_data("bernoulli", 150)
    set.seed(2); X <- matrix(rnorm(150^2), 150); X[lower.tri(X)] <- t(X)[lower.tri(X)]
    estimate(do.call(BM_bernoulli_covariates, c(list("SBM_sym", d$M, list(X)), opts))) },
  "bernoulli_covariates_fast-SBM_sym-300" = { d <- sbm_data("bernoulli", 300)
    set.seed(2); X <- matrix(rnorm(300^2), 300); X[lower.tri(X)] <- t(X)[lower.tri(X)]
    estimate(do.call(BM_bernoulli_covariates_fast, c(list("SBM_sym", d$M, list(X)), opts))) },
  "bernoulli-SBM_sym-sparse-2000" = { d <- sbm_data("bernoulli", 2000, density = c(.05, .01))
    estimate(do.call(BM_bernoulli, c(list("SBM_sym", d$M), opts))) },
  "one-EM-bernoulli-SBM_sym-sparse-4000" = { d <- sbm_data("bernoulli", 4000, density = c(.05, .01))
    Z <- diag(4)[d$z1, ]
    system.time(ns$dispatcher("SBM_sym", list(Z = Z), "bernoulli", list(adjacency = d$M), TRUE))[["elapsed"]] },
  "one-EM-bernoulli-SBM_sym-4000" = { d <- sbm_data("bernoulli", 4000)
    Z <- diag(4)[d$z1, ]
    system.time(ns$dispatcher("SBM_sym", list(Z = Z), "bernoulli", list(adjacency = d$M), TRUE))[["elapsed"]] },
  stop("unknown scenario"))
cat(sprintf("%.2f\n", t))
