## Cases of the non-regression harness: every model, every membership type, with and without
## missing values and covariates. Small networks, so that the whole harness runs in a few
## minutes; the timings are measured separately (bench.R).
##
## Each case is a function returning a list: the model object (not estimated), the data and the
## initial clustering used for the single-EM checks.

make_blocks <- function(n, Q) sort(rep_len(seq_len(Q), n))

noisy <- function(cl, Q, rate = .2) {
  flip <- sample(length(cl), round(rate * length(cl)))
  cl[flip] <- sample(Q, length(flip), TRUE)
  cl
}

symmetrize <- function(M) { M[lower.tri(M)] <- t(M)[lower.tri(M)]; M }

add_na <- function(M, rate = .1, sym = FALSE) {
  M[matrix(runif(length(M)) < rate, nrow(M))] <- NA
  if (sym) M <- symmetrize(M)
  M
}

## a scalar network for the three emission laws
## scale < 1: sparser network (bernoulli, poisson)
scalar_network <- function(law, membership, n1, n2, Q, na = FALSE, scale = 1) {
  z1 <- make_blocks(n1, Q); z2 <- if (membership == "LBM") make_blocks(n2, Q) else z1
  m <- length(z1) * length(z2)
  M <- switch(law,
    bernoulli = { P <- matrix(.1, Q, Q); diag(P) <- .5; P[1, 2] <- .3
                  matrix(rbinom(m, 1, scale * P[z1, z2]), length(z1)) },
    poisson   = { L <- matrix(1, Q, Q); diag(L) <- 4; L[1, 2] <- 2
                  matrix(rpois(m, scale * L[z1, z2]), length(z1)) },
    gaussian  = { Mu <- matrix(0, Q, Q); diag(Mu) <- 2; Mu[1, 2] <- 1
                  matrix(rnorm(m, Mu[z1, z2], 1), length(z1)) })
  if (membership == "SBM_sym") M <- symmetrize(M)
  if (membership != "LBM") diag(M) <- 0
  if (na) M <- add_na(M, sym = membership == "SBM_sym")
  list(M = M, z1 = z1, z2 = z2)
}

## edge covariates (symmetric if needed)
edge_covariates <- function(n1, n2, K, sym) {
  lapply(seq_len(K), function(k) {
    X <- matrix(rnorm(n1 * n2), n1, n2)
    if (sym) X <- symmetrize(X)
    X
  })
}

new_case <- function(name, constructor, membership, data, z1, z2 = NULL, ...) {
  list(name = name, membership = membership,
       model = function() constructor(membership, data, ..., plotting = "", verbosity = 0,
                                      ncores = 1, explore_min = 4, explore_max = 5),
       z1 = z1, z2 = z2)
}

cases <- list()
Q <- 3

## scalar models: 3 laws x 3 memberships, plus missing values and node covariates
for (law in c("bernoulli", "poisson", "gaussian")) {
  ctor <- get(paste0("BM_", law))
  for (membership in c("SBM", "SBM_sym", "LBM")) for (na in c(FALSE, TRUE)) {
    name <- paste(law, membership, if (na) "NA" else "", sep = "/")
    cases[[name]] <- local({
      law <- law; membership <- membership; na <- na; ctor <- ctor
      function() {
        d <- scalar_network(law, membership, 120, 90, Q, na)
        new_case(name, ctor, membership, d$M, d$z1, d$z2)
      }
    })
  }
}
cases[["bernoulli/SBM_sym/nodes_covariates"]] <- function() {
  d <- scalar_network("bernoulli", "SBM_sym", 120, 120, Q)
  X <- cbind(1, rnorm(120))
  new_case("bernoulli/SBM_sym/nodes_covariates", BM_bernoulli, "SBM_sym", d$M, d$z1,
           nodes_covariates = list(node = X))
}
cases[["bernoulli/LBM/nodes_covariates"]] <- function() {
  d <- scalar_network("bernoulli", "LBM", 120, 90, Q)
  new_case("bernoulli/LBM/nodes_covariates", BM_bernoulli, "LBM", d$M, d$z1, d$z2,
           nodes_covariates = list(row = cbind(1, rnorm(120)), col = cbind(1, rnorm(90))))
}

## models with edge covariates (smaller: the generic code paths are slow)
for (model in c("bernoulli_covariates", "bernoulli_covariates_fast", "poisson_covariates",
                "gaussian_covariates")) {
  law <- sub("_.*", "", model)
  for (membership in c("SBM", "SBM_sym", "LBM")) {
    name <- paste(model, membership, sep = "/")
    cases[[name]] <- local({
      model <- model; law <- law; membership <- membership
      function() {
        n1 <- 60; n2 <- if (membership == "LBM") 50 else 60
        d <- scalar_network(law, membership, n1, n2, Q)
        X <- edge_covariates(n1, n2, 2, membership == "SBM_sym")
        if (law == "bernoulli") d$M <- 1 * (d$M + (X[[1]] > 1.5) > 0)
        if (membership != "LBM") diag(d$M) <- 0
        new_case(name, get(paste0("BM_", model)), membership, d$M, d$z1, d$z2, X)
      }
    })
  }
}

## multivariate models: two layers
for (model in c("bernoulli_multiplex", "gaussian_multivariate", "gaussian_multivariate_independent",
                "gaussian_multivariate_independent_homoscedastic")) {
  for (membership in c("SBM", "SBM_sym", "LBM")) {
    name <- paste(model, membership, sep = "/")
    cases[[name]] <- local({
      model <- model; membership <- membership
      function() {
        law <- if (model == "bernoulli_multiplex") "bernoulli" else "gaussian"
        d1 <- scalar_network(law, membership, 60, 50, Q)
        d2 <- scalar_network(law, membership, 60, 50, Q)
        new_case(name, get(paste0("BM_", model)), membership, list(d1$M, d2$M), d1$z1, d1$z2)
      }
    })
  }
}

## sparse networks (adjacency stored as a sparse matrix in the C++), appended to keep the seeds
for (law in c("bernoulli", "poisson")) {
  ctor <- get(paste0("BM_", law))
  for (membership in c("SBM", "SBM_sym", "LBM")) for (na in c(FALSE, TRUE)) {
    name <- paste(law, membership, if (na) "sparse_NA" else "sparse", sep = "/")
    cases[[name]] <- local({
      law <- law; membership <- membership; na <- na; ctor <- ctor
      function() {
        d <- scalar_network(law, membership, 200, 150, Q, na, scale = if (law == "bernoulli") .25 else .04)
        new_case(name, ctor, membership, d$M, d$z1, d$z2)
      }
    })
  }
}
